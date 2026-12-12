"""Best chi2 of a canonical scalar with |dlnV/dphi| <= lam_max and slope knots of spacing dt.

Usage: python fit_kg.py CAT DT [LAMS...]     (DT = 'exp' means one constant slope: exponential potential)
Writes runs/kg_<CAT>_<DT>.json. For each lam_max it keeps every start and the best result.
"""
import json, os, sys, time, zlib
import numpy as np
from scipy.optimize import minimize
from lik import SN, AX_B, AX_C, RES
from kg import Engine, T_KNOT

LAMS = [1, 2, 3, 5, 10, 50]
SCALE_P = np.array([1.46e-4, 1.3e-3, 0.06, 0.03])


def knots_for(dt):
    if dt == 'exp':
        return np.array([0.0])
    return np.round(np.arange(0, T_KNOT + 1e-9, float(dt)), 10)


def make_objective(E, K):
    sc = np.r_[SCALE_P, np.ones(K)]
    n = 4 + K
    eps = np.r_[np.full(4, 1e-4), np.full(K, 1e-5)]

    def fg(s):
        th = s * sc
        batch = np.repeat(th[None], 2 * n + 1, 0)
        for i in range(n):
            batch[1 + i, i] += eps[i] * sc[i]
            batch[1 + n + i, i] -= eps[i] * sc[i]
        v, pen = E.chi2(batch)
        tot = v + pen
        if not np.all(np.isfinite(tot)):
            tot = np.where(np.isfinite(tot), tot, 1e12)
        G = (tot[1:n + 1] - tot[n + 1:]) / (2 * eps)
        return tot[0], G
    return fg, sc


def run_fit(E, theta0, lam_max, maxiter=600, lam_min=None):
    K = len(E.knots)
    fg, sc = make_objective(E, K)
    lo = np.r_[AX_B[0] + 1e-9, AX_C[0] + 1e-9, 0.06, np.log(0.05), np.full(K, -lam_max if lam_min is None else lam_min)]
    hi = np.r_[AX_B[-1] - 1e-9, AX_C[-1] - 1e-9, 0.30, np.log(0.9), np.full(K, lam_max)]
    s0 = np.clip(theta0, lo, hi) / sc
    r = minimize(fg, s0, jac=True, method='L-BFGS-B', bounds=list(zip(lo / sc, hi / sc)),
                 options=dict(maxiter=maxiter, maxfun=2 * maxiter, ftol=1e-13, gtol=1e-7, maxcor=30, maxls=40))
    th = r.x * sc
    v, pen = E.chi2(th[None])
    return th, float(v[0]), float(pen[0]), int(r.nit)


def lcdm_start(cat):
    r = json.loads((RES / 'certificates' / (cat + '.json')).read_text())['cases']['LCDM']['reference']
    return np.r_[r['params'][:3], np.log(r['x0'])]


def interp_knots(th_from, kn_from, kn_to):
    if len(kn_from) == 1:
        return np.r_[th_from[:4], np.full(len(kn_to), th_from[4])]
    return np.r_[th_from[:4], np.interp(kn_to, kn_from, th_from[4:])]


if __name__ == '__main__':
    np.seterr(all='ignore')
    cat, dt = sys.argv[1], sys.argv[2]
    lams = [float(x) for x in sys.argv[3:]] or LAMS
    sn = None if cat == 'BAO' else SN(cat)
    kn = knots_for(dt)
    E = Engine(sn, kn)
    K = len(kn)
    base = lcdm_start(cat)
    rng = np.random.default_rng(zlib.crc32(f"{cat}{dt}".encode()))
    fn = f'runs/kg_{cat}_{dt}.json'
    out = json.load(open(fn)) if os.path.exists(fn) else dict(cat=cat, dt=dt, knots=kn.tolist(), results={})
    done = sorted((float(k), v) for k, v in out['results'].items())
    prev = None
    for lam in lams:
        below = [v for k, v in done if k < lam]
        if below:
            prev = np.array(below[-1]['theta'])
        t0 = time.time()
        starts = {'const_0.3': np.r_[base, np.full(K, 0.3 * lam)],
                  'const_max': np.r_[base, np.full(K, lam)]}
        if lam > 1 and lam <= 3:
            starts['const_1'] = np.r_[base, np.full(K, 1.0)]
        if prev is not None:
            starts['warm_prev_lam'] = prev
        if 1 < K <= 16:
            starts['rand'] = np.r_[base, rng.uniform(-0.2, 1.0, K) * lam]
        if prev is not None:
            starts['nonneg_from_prev'] = np.r_[prev[:4], np.clip(prev[4:], 0, None)]
        if os.environ.get('WARM_ONLY') and prev is not None:      # cheap mode for the high-lam rungs
            starts = {k: v for k, v in starts.items() if k in ('warm_prev_lam', 'nonneg_from_prev', 'const_max')}
        runs = {}
        best = None
        for name, s0 in starts.items():
            th, v, pen, nit = run_fit(E, s0, lam, lam_min=0.0 if name.startswith('nonneg') else None)
            runs[name] = dict(chi2=v, pen=pen, nit=nit)
            if pen < 1e-6 and (best is None or v < best[1]):
                best = (th, v)
        if best is None:
            print(cat, dt, lam, 'no monotonic start', {k: round(r['chi2'], 4) for k, r in runs.items()}, flush=True)
            continue
        prev = best[0]
        done.append((lam, dict(theta=best[0].tolist())))
        out['results'][str(lam)] = dict(chi2=best[1], theta=best[0].tolist(), runs=runs)
        print(cat, dt, lam, 'best %.6f' % best[1], {k: round(r['chi2'], 4) for k, r in runs.items()},
              '%.0fs' % (time.time() - t0), flush=True)
        json.dump(out, open(fn, 'w'), indent=1)
