"""Independent verification of a Klein-Gordon fit.

1. Re-solve the field equations with scipy solve_ivp (DOP853, rtol 1e-12), with B(y) evaluated exactly
   (no precomputed grid), in the classic variables x = phi'/sqrt(6), y = sqrt(U/(B+X)).
2. Compute chi2 with lik.chi2_quad (scipy.integrate.quad, epsabs = epsrel = 1e-13).
3. Reconstruct the potential from the expansion history X(z) alone (inverse problem) and
   measure max |dlnV/dphi|, max |dw/dt|, and the w range. This does not use lam(t).
"""
import numpy as np
from scipy.integrate import solve_ivp
from lik import B as Bfun, chi2_quad, NW, NK, RAD, NU
from kg import T_KNOT, TOP


def lam_fun(knots, vals):
    knots = np.asarray(knots); vals = np.asarray(vals)
    if len(knots) == 1:
        return lambda t: float(vals[0])
    return lambda t: float(np.interp(t, knots, vals))


def dlnB_dt(t, b, c, mu):
    y = np.exp(t)
    root = np.sqrt(mu * mu + (y * NK) ** 2)
    nus = root @ NW; dnus = (y * NK ** 2 / root) @ NW
    core = b + c + RAD * y + NU * nus
    return 3 + y * (RAD + NU * dnus) / core


def solve_exact(b, c, mu, lnU0, knots, vals):
    """Integrate in N = -t from t = TOP to t = 0. State: p, lnU, phi."""
    lam = lam_fun(knots, vals)

    def rhs(N, s):
        t = -N
        p, lu, phi = s
        U = np.exp(lu); Bi = float(Bfun(np.exp(t), b, c, mu))
        q = p * p
        X = (U + Bi * q / 6) / (1 - q / 6)
        H2 = Bi + X
        epsH = 0.5 * (-dlnB_dt(t, b, c, mu) * Bi / H2 - q)
        la = lam(t)
        return [-(3 + epsH) * p + 3 * la * U / H2, -la * p, p]

    br = sorted(set([float(k) for k in knots if 0 < k < TOP] + [0.0, TOP]))
    sol_parts = []
    s0 = [0.0, lnU0, 0.0]
    edges = br[::-1]
    for a, bb in zip(edges[:-1], edges[1:]):
        r = solve_ivp(rhs, (-a, -bb), s0, method='DOP853', rtol=1e-12, atol=1e-15, dense_output=True)
        assert r.success, r.message
        sol_parts.append((bb, a, r.sol))
        s0 = r.y[:, -1]
    return sol_parts


class KGHistory:
    """History object for lik.chi2_quad, built from the exact solve_ivp solution."""
    kind = 'kg'

    def __init__(self, b, c, mu, lnU0, knots, vals):
        self.b, self.c, self.mu = b, c, mu
        self.parts = solve_exact(b, c, mu, lnU0, knots, vals)
        self.U0 = np.exp(lnU0)
        self.knots = knots

    def state(self, t):
        if t >= TOP:
            return np.array([0.0, np.log(self.U0), 0.0])
        for lo, hi, sol in self.parts:
            if lo <= t <= hi:
                return sol(-t)
        raise ValueError(t)

    def X(self, y):
        y = np.atleast_1d(np.asarray(y, float))
        out = np.empty(len(y))
        for i, yi in enumerate(y):
            t = np.log(yi)
            p, lu, _ = self.state(t)
            Bi = float(Bfun(yi, self.b, self.c, self.mu))
            out[i] = (np.exp(lu) + Bi * p * p / 6) / (1 - p * p / 6)
        return out if out.size > 1 else out[0]

    def breaks_z(self):
        return [float(np.expm1(k)) for k in self.knots if 0 < k < TOP]


def reconstruct(hist, tmax=T_KNOT + 0.5, n=40001):
    """Inverse problem from X(t) only: w, g, phi(t), V(phi), |dlnV/dphi|."""
    t = np.linspace(0, tmax, n)
    y = np.exp(t)
    X = np.array([hist.X(v) for v in y])
    Bv = Bfun(y, hist.b, hist.c, hist.mu)
    lnX = np.log(X)
    g = np.gradient(lnX, t, edge_order=2)
    Om = X / (Bv + X)
    w = g / 3 - 1
    lnV = lnX + np.log(np.clip(6 - g, 1e-300, None))
    dlnV = np.gradient(lnV, t, edge_order=2)
    phit = np.sqrt(np.clip(g * Om, 0, None))
    ok = g > 1e-4                                   # where the field moves measurably
    lam_rec = np.where(ok, np.abs(dlnV) / np.where(phit > 0, phit, 1), 0)
    dwdt = np.gradient(w, t, edge_order=2)
    phi = np.concatenate([[0], np.cumsum(0.5 * (phit[1:] + phit[:-1]) * np.diff(t))])
    return dict(lam_rec_max=float(lam_rec[ok].max()) if ok.any() else 0.0,
                w_min=float(w.min()), w_max=float(w.max()), dwdt_max=float(np.abs(dwdt).max()),
                dphi_total=float(phi[-1]), g_min=float(g.min()), g_max=float(g.max()))


def verify(cat, sn, theta, knots):
    b, c, mu, lnU0 = theta[:4]
    h = KGHistory(b, c, mu, lnU0, knots, theta[4:])
    r = chi2_quad(cat, sn, h, b, c, mu)
    p_min = min(float(sol(np.linspace(-hi, -lo, 400))[0].min()) for lo, hi, sol in h.parts)
    rec = reconstruct(h)
    return dict(chi2_quad=float(r['total']), bao=float(r['bao']), cmb=float(r['cmb']), sn=float(r['sn']),
                quad_err=float(r['quad_err']), xs_over_bs=float(r['xs_over_bs']), p_min=p_min,
                lam_knot_max=float(np.max(np.abs(theta[4:]))), **rec)
