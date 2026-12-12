"""Best chi2 of a canonical-scalar expansion history with a transition-width cap (no slope cap).

History: g(t) = dlnX/dt = 3(1+w), piecewise linear on knots in t = ln(1+z), 0 <= g <= 6 (V >= 0, |w| <= 1).
Width cap: |dw/dt| <= 2/DT, i.e. |dg/dt| <= 6/DT. A full w = -1 -> +1 switch then needs at least DT in t.
The last knot (z = 1000) has g = 0; X is constant above it. Free: b, c, mu, ln x0, g_k.
Optimiser: SLSQP with the exact linear slope constraints and an analytic adjoint gradient.
After the fit, the implied potential slope max |dlnV/dphi| is measured by verify.reconstruct.

Usage: python fit_width.py CAT       (runs DT = 0.5, 0.2, 0.1, 0.05, 0.02 in order, with warm starts)
"""
import json, sys, time
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from lik import *

DTS = [0.5, 0.2, 0.1, 0.05, 0.02]
KNOTS = np.round(np.unique(np.r_[np.arange(0, 1.5, 0.005), np.arange(1.5, np.log(1001.0), 0.05), np.log(1001.0)]), 12)
NK_ = len(KNOTS)
HK = np.diff(KNOTS)


def hat_integral(t):
    """Rows: coefficients c_k with int_0^t g = sum_k c_k g_k (g linear between knots, 0 above last knot)."""
    t = np.asarray(t, float)
    R = np.zeros((len(t), NK_))
    cumw = np.zeros((NK_ - 1, NK_))               # integral over full interval i: h_i/2 (g_i + g_{i+1})
    for i in range(NK_ - 1):
        cumw[i, i] += HK[i] / 2; cumw[i, i + 1] += HK[i] / 2
    pref = np.vstack([np.zeros(NK_), np.cumsum(cumw, axis=0)])   # pref[j] = int_0^{t_j}
    j = np.clip(np.searchsorted(KNOTS, t, side='right') - 1, 0, NK_ - 1)
    for r, (tt, jj) in enumerate(zip(t, j)):
        if jj >= NK_ - 1:
            R[r] = pref[-1]
            continue
        s = tt - KNOTS[jj]; h = HK[jj]
        R[r] = pref[jj]
        R[r, jj] += s - s * s / (2 * h)
        R[r, jj + 1] += s * s / (2 * h)
    return R


def g_of_t(t, g):
    return np.interp(t, KNOTS, g, right=0.0)


class Problem:
    def __init__(self, cat):
        self.cat = cat
        self.sn = sn = None if cat == 'BAO' else SN(cat)
        zsn = sn.zhd if sn is not None else np.array([])
        self.zsn = zsn
        self.ze = ze = np.unique(np.r_[BZ, zsn])
        tn = np.unique(np.r_[np.log1p(ze), KNOTS, np.arange(0, KNOTS[-1], 0.02)])
        tn = tn[np.r_[True, np.diff(tn) > 1e-12]]
        xg, wg = np.polynomial.legendre.leggauss(6)
        h = np.diff(tn)
        self.tq = (tn[:-1, None] + h[:, None] * (xg + 1) / 2).ravel()
        self.wq = (h[:, None] * wg / 2).ravel() * np.exp(self.tq)
        self.nint = len(h); self.seg_of_q = np.repeat(np.arange(self.nint), 6)
        self.tn = tn
        idx = np.searchsorted(tn, np.log1p(ze))
        idx = np.where((idx > 0) & (np.abs(tn[np.clip(idx - 1, 0, None)] - np.log1p(ze)) < 1e-11), idx - 1, idx)
        assert np.max(np.abs(tn[idx] - np.log1p(ze))) < 1e-11
        self.idx_e = idx
        self.idx_b = np.searchsorted(ze, BZ); self.idx_s = np.searchsorted(ze, zsn)
        self.Oq = hat_integral(self.tq); self.Ob = hat_integral(np.log1p(BZ)); self.Oend = hat_integral([KNOTS[-1]])[0]
        self.XT, self.WT = np.polynomial.legendre.leggauss(16)

    def evaluate(self, p, grad=True):
        b, c, mu, lx0 = p[:4]; g = p[4:]
        rd, rs, zs = rulers(b, c, mu)
        A = C100 / rd; x0 = np.exp(lx0)
        Xq = x0 * np.exp(self.Oq @ g); Xb = x0 * np.exp(self.Ob @ g); Xe = x0 * np.exp(self.Oend @ g)
        Bq = B(np.exp(self.tq), b, c, mu)
        fq = 1 / np.sqrt(Bq + Xq)
        seg = np.bincount(self.seg_of_q, fq * self.wq, minlength=self.nint)
        cum = np.r_[0.0, np.cumsum(seg)]
        t0, t1 = self.tn[-1], np.log1p(zs)
        tt = t0 + (t1 - t0) * (self.XT + 1) / 2
        ft = 1 / np.sqrt(B(np.exp(tt), b, c, mu) + Xe)
        wt = (t1 - t0) / 2 * self.WT * np.exp(tt)
        Istar = cum[-1] + ft @ wt
        theta = rs / rd / (A * Istar)
        m = A * cum[self.idx_e]; mb = m[self.idx_b]
        fb = 1 / np.sqrt(B(1 + BZ, b, c, mu) + Xb)
        dh = A * fb; dv = np.cbrt(BZ * mb * mb * dh)
        pred = np.where(BK == 'DM', mb, np.where(BK == 'DH', dh, dv))
        rb = pred - BV; Cr = cho_solve(BCF, rb)
        rc = np.array([theta, b, c]) - CMB_MEAN; Sr = CMB_ICOV @ rc
        chi = rb @ Cr + rc @ Sr
        sn = self.sn
        if sn is not None:
            msn = m[self.idx_s]
            r = ALPHA * np.log((1 + sn.zhel) * msn) - sn.obs
            Wr = sn._apply(r); num = r @ sn.W1
            chi += r @ Wr - num * num / sn.S
        if not grad:
            return chi
        dm = np.zeros(len(self.ze)); gb = 2 * Cr
        dmb = np.where(BK == 'DM', gb, np.where(BK == 'DV', gb * 2 * dv / (3 * mb), 0.0))
        ddh = np.where(BK == 'DH', gb, np.where(BK == 'DV', gb * dv / (3 * dh), 0.0))
        np.add.at(dm, self.idx_b, dmb)
        if sn is not None:
            Pr = Wr - sn.W1 * num / sn.S
            np.add.at(dm, self.idx_s, 2 * ALPHA * Pr / msn)
        node_w = np.zeros(len(self.tn)); np.add.at(node_w, self.idx_e, dm * A)
        dIstar = 2 * Sr[0] * (-theta / Istar)
        suffix = np.cumsum(node_w[::-1])[::-1][1:]
        dseg = suffix + dIstar
        gq = dseg[self.seg_of_q] * self.wq * (-0.5) * fq ** 3 * Xq
        gbz = ddh * A * (-0.5) * fb ** 3 * Xb
        gt = (dIstar * wt) @ ((-0.5) * ft ** 3) * Xe
        G = np.zeros_like(p)
        G[4:] = self.Oq.T @ gq + self.Ob.T @ gbz + self.Oend * gt
        G[3] = gq.sum() + gbz.sum() + gt
        for i, e in zip(range(3), (2e-7, 2e-6, 1e-5)):
            pp = p.copy(); pm = p.copy(); pp[i] += e; pm[i] -= e
            G[i] = (self.evaluate(pp, False) - self.evaluate(pm, False)) / (2 * e)
        return chi, G


class WidthHistory:
    """lik.History-compatible object for the quad replay."""
    kind = 'width'

    def __init__(self, p):
        self.b, self.c, self.mu = p[:3]; self.x0 = np.exp(p[3]); self.g = g = np.asarray(p[4:])
        self.pref = np.r_[0.0, np.cumsum(HK / 2 * (g[:-1] + g[1:]))]   # int_0^{t_j} g

    def lnX_rel(self, t):
        """int_0^t g, exact for piecewise-linear g (g = 0 above the last knot)."""
        t = np.minimum(np.asarray(t, float), KNOTS[-1])
        j = np.clip(np.searchsorted(KNOTS, t, side='right') - 1, 0, NK_ - 2)
        s = t - KNOTS[j]; h = HK[j]; g = self.g
        return self.pref[j] + s * g[j] + s * s / (2 * h) * (g[j + 1] - g[j])

    def X(self, y):
        t = np.log(np.atleast_1d(np.asarray(y, float)))
        v = self.x0 * np.exp(self.lnX_rel(t))
        return v if v.size > 1 else v[0]

    def breaks_z(self):
        act = np.where(self.g > 1e-9)[0]
        ks = set()
        for k in act:
            for kk in (k - 1, k, k + 1):
                if 0 < kk < NK_:
                    ks.add(KNOTS[kk])
        return [float(np.expm1(k)) for k in sorted(ks)]


def lipschitz_envelope(g, cap, upper=True):
    """Smallest cap-Lipschitz majorant (upper) or largest minorant (lower) of g on KNOTS."""
    g = g.copy()
    for _ in range(2):
        for k in range(NK_ - 1):
            lim = cap * HK[k]
            g[k + 1] = max(g[k + 1], g[k] - lim) if upper else min(g[k + 1], g[k] + lim)
        for k in range(NK_ - 2, -1, -1):
            lim = cap * HK[k]
            g[k] = max(g[k], g[k + 1] - lim) if upper else min(g[k], g[k + 1] + lim)
    return np.clip(g, 0, 6)


def fit(P, s0, cap, maxiter=3000):
    SC = np.r_[1.46e-4, 1.3e-3, 0.06, 0.03, np.ones(NK_)]
    lo = np.r_[AX_B[0] + 1e-9, AX_C[0] + 1e-9, 0.06, np.log(0.05), np.zeros(NK_)]
    hi = np.r_[AX_B[-1] - 1e-9, AX_C[-1] - 1e-9, 0.30, np.log(0.9), np.full(NK_ - 1, 6.0), 0.0]
    D = np.zeros((NK_ - 1, 4 + NK_))
    for k in range(NK_ - 1):
        D[k, 4 + k] = -1; D[k, 5 + k] = 1
    Ds = D * SC                                   # constraint in scaled variables
    lim = cap * HK
    cons = [dict(type='ineq', fun=lambda s: lim - Ds @ s, jac=lambda s: -Ds),
            dict(type='ineq', fun=lambda s: lim + Ds @ s, jac=lambda s: Ds)]
    fun = lambda s: P.evaluate(s * SC)
    def fg(s):
        v, G = fun(s); return v, G * SC
    r = minimize(fg, np.clip(s0, lo, hi) / SC, jac=True, method='SLSQP', bounds=list(zip(lo / SC, hi / SC)),
                 constraints=cons, options=dict(maxiter=maxiter, ftol=1e-12))
    p = np.clip(r.x * SC, lo, hi)
    p[4:] = lipschitz_envelope(p[4:], cap * (1 - 1e-12), upper=False)  # exact feasibility (tiny change)
    viol = float(np.max(np.abs(np.diff(p[4:])) - lim))
    return p, float(P.evaluate(p, False)), viol, int(r.nit), str(r.message)


if __name__ == '__main__':
    np.seterr(all='ignore')
    cat = sys.argv[1]
    P = Problem(cat)
    cert = json.loads((RES / 'certificates' / (cat + '.json')).read_text())
    ref = cert['cases']['switch']['reference']; lref = cert['cases']['LCDM']['reference']
    base = np.r_[lref['params'][:3], np.log(lref['x0'])]
    # witness g projected on knots (average over +-half spacing)
    tf = np.linspace(0, KNOTS[-1], 2_000_001)
    gw = (6 - 2e-10) * sum(expit((tf - a) / 2e-6) - expit((tf - b) / 2e-6) for a, b in ref['ends'])
    cell = np.searchsorted(0.5 * (KNOTS[1:] + KNOTS[:-1]), tf)
    gproj = np.bincount(cell, gw, NK_) / np.maximum(np.bincount(cell, None, NK_), 1)
    out = dict(cat=cat, knots=KNOTS.tolist(), results={})
    prev = None
    for dt in DTS:
        cap = 6.0 / dt
        t0 = time.time()
        starts = {'lcdm_like': np.r_[base, np.full(NK_ - 1, 0.01), 0.0],
                  'witness_widened': np.r_[ref['params'][:3], np.log(ref['x0']), lipschitz_envelope(gproj, cap, True)],
                  'witness_eroded': np.r_[ref['params'][:3], np.log(ref['x0']), lipschitz_envelope(gproj, cap, False)]}
        if prev is not None:
            starts['warm_prev_dt'] = prev
        for nm in starts:
            starts[nm][-1] = 0.0
        runs = {}; best = None
        for nm, s0 in starts.items():
            p, v, viol, nit, msg = fit(P, s0, cap)
            runs[nm] = dict(chi2=v, viol=viol, nit=nit, msg=msg)
            if viol <= 1e-9 and (best is None or v < best[1]):
                best = (p, v)
        prev = best[0]
        out['results'][str(dt)] = dict(chi2=best[1], theta=best[0].tolist(), cap_dg_dt=cap, runs=runs)
        print(cat, dt, 'best %.6f' % best[1], {k: (round(r['chi2'], 4), r['nit']) for k, r in runs.items()},
              '%.0fs' % (time.time() - t0), flush=True)
        json.dump(out, open(f'runs/width_{cat}.json', 'w'), indent=1)
