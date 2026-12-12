"""Independent likelihood (copied unchanged in logic from the Opus audit).

Written from scratch. It reads only the raw public files in the
Starcream cosmology directory, plus two pinned definitions of the
surrogate model: the Planck early-LCDM Gaussian (public README values)
and the CAMB ruler grid in grid.json (the surrogate definition).
No code from Astra's scripts is imported.
"""
import hashlib, json, os
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.linalg import cho_factor, cho_solve
from astropy.io import fits

# COSMO_DATA_DIR: folder with the public cosmology inputs pinned in ../inputs.json.
DATA = Path(os.environ.get('COSMO_DATA_DIR', 'cosmology'))
RES = Path(__file__).resolve().parent.parent
C100 = 2997.92458          # c / (100 km/s/Mpc) in Mpc
ALPHA = 5.0 / np.log(10.0)

# ---------------------------------------------------------------- hashes
def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def check_hashes():
    pinned = json.loads((RES / 'inputs.json').read_text())
    out = {}
    for name, h in pinned.items():
        p = RES / name if name in ('grid.json', 'provenance/Planck.md') else DATA / name
        got = sha(p)
        out[name] = (got == h, got)
    return out

# ---------------------------------------------------------------- Planck early-LCDM Gaussian
# Lemos & Lewis (PlanckEarlyLCDM README), order (theta_star, ombh2, omch2).
CMB_MEAN = np.array([1.04103e-2, 0.02223, 0.1192])
CMB_COV = np.array([[6.62099420e-12, 1.24442058e-10, -1.31731741e-09],
                    [1.24442058e-10, 2.13441666e-08, -1.15345007e-07],
                    [-1.31731741e-09, -1.15345007e-07, 1.69776300e-06]])
CMB_ICOV = np.linalg.inv(CMB_COV)

# ---------------------------------------------------------------- DESI DR2 BAO
def load_bao():
    z, v, kind = [], [], []
    for ln in (DATA / 'mean.txt').read_text().splitlines():
        if ln.startswith('#') or not ln.strip():
            continue
        a, b, c = ln.split()
        z.append(float(a)); v.append(float(b)); kind.append(c.split('_')[0])
    C = np.loadtxt(DATA / 'cov.txt')
    assert C.shape == (13, 13) and np.allclose(C, C.T, rtol=0, atol=0)
    return np.array(z), np.array(v), np.array(kind), C

BZ, BV, BK, BC = load_bao()
BCF = cho_factor(BC)

# ---------------------------------------------------------------- supernovae
class SN:
    """Profiled SN likelihood. chi2 = min_M (r+M)^T W (r+M)."""
    def __init__(self, name):
        self.name = name
        if name == 'Pantheon':
            import pandas as pd
            t = pd.read_csv(DATA / 'pantheon_plus.dat', sep=r'\s+')
            n = len(t)
            raw = np.loadtxt(DATA / 'pantheon_plus_cov.txt')
            assert int(raw[0]) == n == 1701
            C = raw[1:].reshape(n, n)
            self.asym = float(np.max(np.abs(C - C.T)))
            C = 0.5 * (C + C.T)
            m = t['zHD'].values > 0.01
            self.zhd = t['zHD'].values[m]; self.zhel = t['zHEL'].values[m]
            self.obs = t['m_b_corr'].values[m]
            Cm = C[np.ix_(m, m)]
            self.cf = cho_factor(Cm)
            self.mode = 'cov'
        elif name == 'Dovekie':
            import pandas as pd
            rows = [ln.split() for ln in (DATA / 'des_dovekie_hd.csv').read_text().splitlines()
                    if ln.startswith('SN:')]
            hdr = [ln for ln in (DATA / 'des_dovekie_hd.csv').read_text().splitlines()
                   if ln.startswith('VARNAMES:')][0].split()[1:]
            t = pd.DataFrame([r[1:] for r in rows], columns=hdr)
            self.zhd = t['zHD'].astype(float).values
            self.zhel = t['zHEL'].astype(float).values
            self.obs = t['MU'].astype(float).values
            d = np.load(DATA / 'des_dovekie_cov.npz')
            n = int(d['nsn'][0]); assert n == len(self.zhd) == 1820
            W = np.zeros((n, n)); W[np.triu_indices(n)] = d['cov']
            il = np.tril_indices(n, -1); W[il] = W.T[il]
            self.W = W; self.mode = 'prec'
        elif name == 'Union':
            a = fits.getdata(DATA / 'union3p1.fits').astype(np.float64)
            self.zhd = a[0, 1:].copy(); self.zhel = self.zhd.copy()
            self.obs = a[1:, 0].copy(); W = a[1:, 1:].copy()
            self.asym = float(np.max(np.abs(W - W.T)))
            self.W = 0.5 * (W + W.T); self.mode = 'prec'
        else:
            raise ValueError(name)
        self.n = len(self.zhd)
        one = np.ones(self.n)
        self.W1 = self._apply(one)
        self.S = one @ self.W1

    def _apply(self, v):
        return cho_solve(self.cf, v) if self.mode == 'cov' else self.W @ v

    def chi2(self, dm_hd, return_offset=False):
        """dm_hd: D_M/r_d (any common scale) at zHD; offset is profiled."""
        r = ALPHA * np.log((1.0 + self.zhel) * dm_hd) - self.obs
        Wr = self._apply(r)
        num = r @ self.W1
        c = r @ Wr - num * num / self.S
        if return_offset:
            return c, -num / self.S
        return c

# ---------------------------------------------------------------- background (surrogate definition)
GRID = json.loads((RES / 'grid.json').read_text())
AX_M = np.array(GRID['mass']); AX_B = np.array(GRID['b']); AX_C = np.array(GRID['c'])
RUL = np.array(GRID['rulers'])           # [mass, b, c, (rd, rstar, zstar)]
assert RUL.shape == (5, 17, 17, 3)
RAD = GRID['rad']; NU = GRID['nu']; NW = np.array(GRID['weights']); NK = np.array(GRID['mom'])

def rulers(b, c, mu):
    """Trilinear interpolation, written independently."""
    def loc(ax, x):
        j = int(np.clip(np.searchsorted(ax, x) - 1, 0, len(ax) - 2))
        return j, (x - ax[j]) / (ax[j + 1] - ax[j])
    i, ti = loc(AX_M, mu); j, tj = loc(AX_B, b); k, tk = loc(AX_C, c)
    out = np.zeros(3)
    for di, wi in ((0, 1 - ti), (1, ti)):
        for dj, wj in ((0, 1 - tj), (1, tj)):
            for dk, wk in ((0, 1 - tk), (1, tk)):
                out += wi * wj * wk * RUL[i + di, j + dj, k + dk]
    return out

def B(y, b, c, mu):
    y = np.asarray(y, dtype=float)
    nus = np.sqrt(mu * mu + (y[..., None] * NK) ** 2) @ NW
    return y ** 3 * (b + c + RAD * y + NU * nus)

# ---------------------------------------------------------------- dark-energy histories
DELTA, EPS = 2e-6, 1e-10

def lnX_smooth(t, ends):
    t = np.asarray(t, dtype=float)
    s = EPS * t
    for a, bb in ends:
        s = s + (6 - 2 * EPS) * DELTA * (np.logaddexp(0, (t - a) / DELTA) - np.logaddexp(0, (t - bb) / DELTA))
    return s

def g_smooth(t, ends):
    from scipy.special import expit
    t = np.asarray(t, dtype=float)
    g = EPS + 0 * t
    for a, bb in ends:
        g = g + (6 - 2 * EPS) * (expit((t - a) / DELTA) - expit((t - bb) / DELTA))
    return g

def lnX_cpl(t, w0, wa):
    t = np.asarray(t, dtype=float)
    return 3 * ((1 + w0 + wa) * t + wa * np.expm1(-t))

class History:
    def __init__(self, kind, x0, ends=(), w0=-1.0, wa=0.0):
        self.kind, self.x0, self.ends, self.w0, self.wa = kind, x0, [tuple(e) for e in ends], w0, wa
    def X(self, y):
        t = np.log(y)
        if self.kind == 'LCDM':
            return self.x0 + 0 * t
        if self.kind == 'CPL':
            return self.x0 * np.exp(lnX_cpl(t, self.w0, self.wa))
        return self.x0 * np.exp(lnX_smooth(t, self.ends))
    def breaks_z(self):
        if self.kind != 'switch':
            return []
        pts = []
        for e in self.ends:
            for t0 in e:
                for k in (-60, -20, -8, -3, -1, 0, 1, 3, 8, 20, 60):
                    tt = t0 + k * DELTA
                    if tt > 0:
                        pts.append(np.expm1(tt))
        return pts

# ---------------------------------------------------------------- quad distances
EPSA = EPSR = 1e-13

def distances_quad(hist, b, c, mu, rd, zeval):
    """m(z)=D_M/r_d at each z in zeval via scipy quad, cumulative over sorted nodes."""
    f = lambda z: 1.0 / np.sqrt(float(B(1 + z, b, c, mu)) + float(hist.X(1 + z)))
    zeval = np.asarray(zeval, dtype=float)
    nodes = np.unique(np.r_[0.0, zeval, [z for z in hist.breaks_z() if z < zeval.max()]])
    acc = np.zeros(len(nodes)); worst = 0.0
    for i in range(1, len(nodes)):
        v, e = quad(f, nodes[i - 1], nodes[i], epsabs=EPSA, epsrel=EPSR, limit=200)
        acc[i] = acc[i - 1] + v; worst = max(worst, e)
    m = (C100 / rd) * acc[np.searchsorted(nodes, zeval)]
    return m, worst

def mstar_quad(hist, b, c, mu, rd, zs, z0, m0):
    """Extend from z0 (where m=m0) to z*."""
    f = lambda z: 1.0 / np.sqrt(float(B(1 + z, b, c, mu)) + float(hist.X(1 + z)))
    pts = [z0] + [p for p in (2.0, 5.0, 10.0, 30.0, 100.0, 300.0) if z0 < p < zs] + [zs]
    s = 0.0
    for a, bb in zip(pts[:-1], pts[1:]):
        v, e = quad(f, a, bb, epsabs=EPSA, epsrel=EPSR, limit=400)
        s += v
    return m0 + (C100 / rd) * s

def chi2_quad(cat, sn, hist, b, c, mu):
    rd, rs, zs = rulers(b, c, mu)
    ze = np.unique(np.r_[BZ, sn.zhd if sn is not None else []])
    m, err = distances_quad(hist, b, c, mu, rd, ze)
    md = dict(zip(ze, m))
    mstar = mstar_quad(hist, b, c, mu, rd, zs, ze.max(), m[-1])
    theta = rs / rd / mstar
    pred = []
    for z, k in zip(BZ, BK):
        dm = md[z]; dh = (C100 / rd) / np.sqrt(float(B(1 + z, b, c, mu)) + float(hist.X(1 + z)))
        pred.append(dm if k == 'DM' else dh if k == 'DH' else np.cbrt(z * dm * dm * dh))
    rb = np.array(pred) - BV
    cb = rb @ cho_solve(BCF, rb)
    rc = np.array([theta, b, c]) - CMB_MEAN
    cc = rc @ CMB_ICOV @ rc
    cs = sn.chi2(np.array([md[z] for z in sn.zhd])) if sn is not None else 0.0
    xs_over_bs = float(hist.X(1 + zs) / B(1 + zs, b, c, mu))
    return dict(total=cb + cc + cs, bao=cb, cmb=cc, sn=cs, theta=theta, quad_err=err,
                xs_over_bs=xs_over_bs, rd=rd, rs=rs, zs=zs, pred=np.array(pred))

# ---------------------------------------------------------------- fast Gauss-Legendre engine (for optimisation)
class Fast:
    """Fixed-node Gauss-Legendre distances for smooth histories (LCDM, CPL, binned g)."""
    def __init__(self, sn, ng=6, zmax_grid=2.5, nhi=160, extra_nodes=()):
        self.sn = sn
        zsn = sn.zhd if sn is not None else np.array([])
        self.ze = np.unique(np.r_[BZ, zsn])
        nodes = np.unique(np.r_[0.0, self.ze, np.linspace(0, zmax_grid, 60), np.asarray(extra_nodes, float)])
        x, w = np.polynomial.legendre.leggauss(ng)
        h = np.diff(nodes)
        self.zq = (nodes[:-1, None] + h[:, None] * (x + 1) / 2).ravel()
        self.wq = (h[:, None] * w / 2).ravel()
        self.ng = ng; self.nodes = nodes; self.nint = len(h)
        self.idx_e = np.searchsorted(nodes, self.ze)
        self.idx_b = np.searchsorted(self.ze, BZ)
        self.idx_s = np.searchsorted(self.ze, zsn) if sn is not None else None
        xh, wh = np.polynomial.legendre.leggauss(nhi)
        self.xh, self.wh = xh, wh
        self.zlast = nodes[-1]

    def run(self, b, c, mu, Xfun, want=False):
        rd, rs, zs = rulers(b, c, mu)
        yq = 1 + self.zq
        f = 1.0 / np.sqrt(B(yq, b, c, mu) + Xfun(yq))
        seg = (f * self.wq).reshape(self.nint, self.ng).sum(1)
        cum = np.r_[0.0, np.cumsum(seg)]
        m = (C100 / rd) * cum[self.idx_e]
        # high z in t = ln(1+z)
        t0, t1 = np.log1p(self.zlast), np.log1p(zs)
        th = t0 + (t1 - t0) * (self.xh + 1) / 2
        yh = np.exp(th)
        fh = yh / np.sqrt(B(yh, b, c, mu) + Xfun(yh))
        mstar = (C100 / rd) * (cum[-1] + (t1 - t0) / 2 * (fh @ self.wh))
        theta = rs / rd / mstar
        mb = m[self.idx_b]
        dh = (C100 / rd) / np.sqrt(B(1 + BZ, b, c, mu) + Xfun(1 + BZ))
        pred = np.where(BK == 'DM', mb, np.where(BK == 'DH', dh, np.cbrt(BZ * mb * mb * dh)))
        rb = pred - BV
        cb = rb @ cho_solve(BCF, rb)
        rc = np.array([theta, b, c]) - CMB_MEAN
        cc = rc @ CMB_ICOV @ rc
        cs = self.sn.chi2(m[self.idx_s]) if self.sn is not None else 0.0
        if want:
            return dict(total=cb + cc + cs, bao=cb, cmb=cc, sn=cs, theta=theta)
        return cb + cc + cs
