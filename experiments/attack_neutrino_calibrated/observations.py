"""Read the archived Gaussian data and remove the supernova magnitude offset."""
from functools import lru_cache
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.table import Table
from scipy.interpolate import CubicSpline
from scipy.linalg import cholesky, solve_triangular

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "datasets" / "cosmology"
PRIOR_WORK = HERE.parent / "attack_neutrino_quintessence"
NAMES = ("base", "Pantheon+", "Dovekie", "Union3.1")
KNOTS = np.geomspace(.009, 2.4, 72)


def white(chol, x):
    return solve_triangular(chol, x, lower=True, check_finite=False)


class Supernova:
    def __init__(self, name, z, zhel, data, matrix, precision):
        self.name = name
        self.z = z
        self.zhel = zhel
        self.y = data
        self.factor = cholesky(matrix, lower=True)
        self.precision = precision
        self.one = self.whiten(np.ones(len(z)))
        self.offset_norm = self.one @ self.one
        # The interpolated function is 5 log10(D_M/z). Use log redshift as the coordinate.
        weights = CubicSpline(np.log(KNOTS), np.eye(len(KNOTS)))(np.log(z))
        data_offset = 25 + 5 * np.log10(z * (1 + zhel)) - data
        design = self.project(self.whiten(np.column_stack([weights, data_offset])))
        # QR preserves the norm for every interpolated distance curve, including the
        # part of the observed residual orthogonal to the interpolation functions.
        self.response = np.linalg.qr(design, mode="r")
        self.n = len(z)

    def whiten(self, x):
        if self.precision:
            return self.factor.T @ x
        return white(self.factor, x)

    def project(self, y):
        weight = (self.one @ y) / self.offset_norm
        if y.ndim == 1:
            return y - self.one * weight
        return y - self.one[:, None] * weight

    def residual(self, dm_knots):
        return self.response @ np.r_[5 * np.log10(dm_knots / KNOTS), 1.]

    def direct(self, bg):
        dm = bg.comoving_radial_distance(self.z)
        return self.project(self.whiten(25 + 5 * np.log10(dm * (1 + self.zhel)) - self.y))


@lru_cache(maxsize=1)
def catalogs():
    p = Table.read(DATA / "pantheon_plus.dat", format="ascii.basic", guess=False)
    keep = np.asarray(p["zHD"]) > .01
    cov = np.loadtxt(DATA / "pantheon_plus_cov.txt")
    assert cov[0] == len(p) and cov.size == 1 + len(p)**2
    cov = cov[1:].reshape(len(p), len(p))[np.ix_(keep, keep)]
    pantheon = Supernova("Pantheon+", *(np.asarray(p[k][keep]) for k in
                          ("zHD", "zHEL", "m_b_corr")), cov, False)
    d = Table.read(DATA / "des_dovekie_hd.csv", format="ascii.basic", guess=False, comment="#")
    with np.load(DATA / "des_dovekie_cov.npz") as arc:
        n = int(arc["nsn"][0])
        assert len(d) == n and np.all(d["zHD"] > 0)
        mat = np.zeros((n, n))
        mat[np.triu_indices(n)] = arc["cov"]
        mat += np.triu(mat, 1).T
    des = Supernova("Dovekie", *(np.asarray(d[k]) for k in ("zHD", "zHEL", "MU")), mat, True)
    u = fits.getdata(DATA / "union3p1.fits").astype(float)
    union = Supernova("Union3.1", u[0, 1:], u[0, 1:], u[1:, 0], u[1:, 1:], True)
    return (pantheon, des, union)


def select(v, name):
    if name == "base":
        return v[..., :648]
    start = 648
    for sn in catalogs():
        size = len(sn.response)
        if sn.name == name:
            return np.concatenate((v[..., :648], v[..., start:start + size]), axis=-1)
        start += size
    raise KeyError(name)

