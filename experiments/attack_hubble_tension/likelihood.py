"""Load the released distance likelihoods. All distances are in Mpc."""
from pathlib import Path
import json
import os
import numpy as np
from astropy.io import fits
from scipy.linalg import cholesky, solve_triangular

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = ROOT / "datasets" / "cosmology"
C_LIGHT = 299792.458


def dump(name, value):
    target = HERE / name
    temp = target.with_suffix(".part")
    temp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    os.replace(temp, target)


def white(factor, values):
    return solve_triangular(factor, values, lower=True, check_finite=False)


class Supernova:
    """Profile a common magnitude offset with the full covariance."""

    def __init__(self, z, hel, obs, factor, precision=False, cal=None, cep=None):
        self.z, self.hel, self.obs = map(np.asarray, (z, hel, obs))
        self.cal = np.zeros(len(z), dtype=bool) if cal is None else cal
        self.cep = np.zeros(len(z)) if cep is None else cep
        self.factor = factor
        self.precision = precision
        ones = self.whiten(np.ones(len(z)))
        self.unit = ones / np.linalg.norm(ones)
        self.scale = np.linalg.norm(ones)
        if self.cal.any():
            self.design = self.whiten(np.column_stack([self.cal, ~self.cal]).astype(float))
            self.intercept_cov = np.linalg.inv(self.design.T @ self.design)

    def whiten(self, values):
        return self.factor.T @ values if self.precision else white(self.factor, values)

    def raw(self, distance):
        mu = 25 + 5*np.log10((1+self.hel)*distance)
        return self.whiten(np.where(self.cal, self.cep, mu) - self.obs)

    def profile(self, distance):
        y = self.raw(distance)
        shift = -float(self.unit @ y)
        return y + shift*self.unit, shift / self.scale

    def split(self, distance):
        """Fit one intercept per group. The difference measures the scale cost."""
        y = self.raw(distance)
        v = self.intercept_cov
        a = -v @ (self.design.T @ y)
        diff = np.array([-1., 1.])
        r = y + self.design @ a
        variance = float(diff @ v @ diff)
        return dict(cal_intercept=float(a[0]), flow_intercept=float(a[1]),
                    difference_mag=float(diff @ a), sigma_mag=variance**.5,
                    anchor_chi2=float((diff @ a)**2 / variance), shape_chi2=float(r@r))


def pantheon_raw():
    tab = np.genfromtxt(DATA/"pantheon_plus.dat", names=True, dtype=None, encoding="ascii")
    cov = np.loadtxt(DATA/"pantheon_plus_cov.txt",skiprows=1).reshape(len(tab),len(tab))
    if np.max(np.abs(cov - cov.T)) > 3.1e-8:
        raise ValueError("The Pantheon+ covariance has an unexpected asymmetry.")
    return tab, (cov + cov.T) / 2


def load_samples():
    t, cov = pantheon_raw()
    cal = t['IS_CALIBRATOR'].astype(bool)
    def pant(mask, use_cal):
        return Supernova(t['zHD'][mask], t['zHEL'][mask], t['m_b_corr'][mask],
                         cholesky(cov[np.ix_(mask,mask)],lower=True),
                         cal=cal[mask] & use_cal, cep=t['CEPH_DIST'][mask])
    mask = t['zHD'] > .01
    samples = {'Pcal':pant(mask | cal, True), 'Pshape':pant(mask, False)}
    d = np.loadtxt(DATA/'des_dovekie_hd.csv',skiprows=9,usecols=(3,4,5)).T
    packed = np.load(DATA/'des_dovekie_cov.npz')
    n = int(packed['nsn'][0])
    if n != len(d[0]) or not np.all(d[0]>0):
        raise ValueError("Unexpected DES sample or cut.")
    prec = np.zeros((n,n))
    prec[np.triu_indices(n)] = packed['cov']
    prec += np.triu(prec,1).T
    samples['DES'] = Supernova(*d,cholesky(prec,lower=True),precision=True)
    u = np.asarray(fits.getdata(DATA/'union3p1.fits'),dtype=float)
    samples['Union'] = Supernova(u[0,1:],u[0,1:],u[1:,0],
                                cholesky(u[1:,1:],lower=True),precision=True)
    return samples


def load_bao():
    rows = [v.split() for v in (DATA/'mean.txt').read_text().splitlines()
            if v and not v.startswith('#')]
    z = np.array([float(r[0]) for r in rows])
    y = np.array([float(r[1]) for r in rows])
    cov = np.loadtxt(DATA/'cov.txt')
    return z, np.array([r[2][:2] for r in rows]), y, cov


def bao_vector(z, kind, dm, dh):
    return np.select([kind=='DM',kind=='DH'], [dm, dh], np.cbrt(z*dm**2*dh))
