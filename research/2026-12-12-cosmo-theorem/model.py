from pathlib import Path
import json, ast, os, numpy as np
from astropy.io import fits
from scipy.linalg import cho_solve, cho_factor
from functools import lru_cache

D = Path(os.environ.get("THEOREM_COSMOLOGY", "../Starcream/datasets/cosmology"))
grid = json.loads(Path("grid.json").read_text())
baxis, caxis, maxis = (np.array(grid[k]) for k in ["b", "c", "mass"])
table = np.array(grid["rulers"])
nu, rad, w, k = (np.array(grid[x]) for x in ["nu", "rad", "weights", "mom"])
light = 2997.92458
doc = Path("provenance/Planck.md").read_text()
center = np.array(ast.literal_eval(doc.split("means: ")[1].split("covs:")[0].strip())[0])
cc = np.array(ast.literal_eval(doc.split("covs: ")[1].split("input_params:")[0].strip()))
wcc = np.linalg.inv(cc)
rows = [
    (float(z), float(y), t[:2])
    for z, y, t in (ln.split() for ln in (D / "mean.txt").read_text().splitlines()[1:])
]
zb, db, tb = map(np.array, zip(*rows))
cb = np.loadtxt(D / "cov.txt")
wb = np.linalg.inv(cb)
scl = np.sqrt(np.diag(cc))
alpha = 5 / np.log(10.0)
cats = ["BAO", "Pantheon", "Dovekie", "Union"]


def rulers(b, c, m):
    v = table
    for axis, x in [(maxis, m), (baxis, b), (caxis, c)]:
        j = min(len(axis) - 2, max(0, np.searchsorted(axis, x) - 1))
        t = (x - axis[j]) / (axis[j + 1] - axis[j])
        v = v[j] + t * (v[j + 1] - v[j])
    return v


def bg(y, b, c, m):
    return y**3 * (b + c + rad * y + nu * (np.sqrt(m * m + (np.asarray(y)[..., None] * k) ** 2) @ w))


@lru_cache(None)
def sn(cat):
    if cat == "BAO":
        return (np.empty(0),) * 3 + (np.empty((0, 0)),)
    if cat == "Pantheon":
        z, h, d = np.loadtxt(D / "pantheon_plus.dat", skiprows=1, usecols=[2, 6, 8], unpack=True)
        C = np.loadtxt(D / "pantheon_plus_cov.txt", skiprows=1).reshape(len(z), len(z))
        ix = z > 0.01
        z, h, d = z[ix], h[ix], d[ix]
        C = (C + C.T)[np.ix_(ix, ix)] / 2
        W = cho_solve(cho_factor(C), np.eye(len(C)))
    elif cat == "Dovekie":
        z, h, d = np.loadtxt(D / "des_dovekie_hd.csv", skiprows=9, usecols=(3, 4, 5), unpack=True)
        a = np.load(D / "des_dovekie_cov.npz")
        assert len(z) == a["nsn"][0] == 1820 and (z > 0).all()
        W = np.zeros((len(z), len(z)))
        W[np.triu_indices(len(z))] = a["cov"]
        W += np.triu(W, 1).T
    elif cat == "Union":
        a = fits.getdata(D / "union3p1.fits").astype(float)
        z = h = a[0, 1:]
        W = a[1:, 1:]
        d = a[1:, 0]
    else:
        raise ValueError(cat)
    return z, h, d, (W + W.T) / 2


@lru_cache(None)
def data(cat):
    z, h, d, W = sn(cat)
    if len(z):
        W1 = W.sum(axis=1)
        return z, d - alpha * np.log1p(h), W1 / W1.sum(), W - np.outer(W1, W1) / W1.sum()
    return z, d, z, W


sample = None


def score(cat, m, q, ms, th, b, c):
    zb1, y, off, P = data(cat)
    r = alpha * np.log(ms) - y
    M = -off @ r
    r += M
    sr = P @ r
    pr = np.where(tb == "DM", m, np.where(tb == "DH", q, np.cbrt(zb * m * m * q)))
    rb = pr - (db if sample is None else sample[0])
    sc = wb @ rb
    rc = np.array([th, b, c]) - (center if sample is None else sample[1])
    wc = wcc @ rc
    f = np.array([rb @ sc, rc @ wc, r @ sr])
    gm = sc * ((tb == "DM") + (tb == "DV") * 2 * pr / (3 * m))
    gq = sc * ((tb == "DH") + (tb == "DV") * pr / (3 * q))
    return f, dict(bao=pr.tolist(), offset=float(M), theta=float(th)), (gm, gq, alpha * sr / ms, wc)


def par(v):
    th, b, c = center + scl * v[:3]
    return b, c, 0.06 + 0.06 * v[3], th


bounds = [(-8, 8), (-5.99999, 5.99999), (-5.99999, 5.99999), (0, 4.0)]


def physpars(v):
    b, c, mass, th = par(v)
    rd, rs, zs = rulers(b, c, mass)
    return b, c, mass, th, rd, rs, zs


def smoother(t, ends, width=2e-6, eps=1.0e-10):
    p = eps * np.asarray(t)
    for a, b in ends:
        p = p + (6 - 2 * eps) * width * (
            np.logaddexp(0, (t - a) / width) - np.logaddexp(0, (t - b) / width)
        )
    return p


def field(t, fit):
    x = fit["x0"]
    if fit["kind"] == "CPL":
        w0, wa = fit["eq"]
        return x * np.exp(3 * ((1 + w0 + wa) * t + wa * np.expm1(-t)))
    if fit["kind"] == "LCDM":
        return x + 0 * np.asarray(t)
    return x * np.exp(smoother(t, fit["ends"]))
