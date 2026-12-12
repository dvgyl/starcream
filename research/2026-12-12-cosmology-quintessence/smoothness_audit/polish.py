"""Monotone repair pass for the Klein-Gordon ladder.

A configuration (dt1, lam1) is a subset of (dt2, lam2) when lam1 <= lam2 and the knots of dt1 are a subset
of the knots of dt2 (a constant slope, 'exp', is a subset of every knot set). The true optimum of the larger
set can only be lower. When a subset configuration has a lower chi2, the fit restarts from that solution.
The pass repeats until no configuration improves. Output: runs/kg_final.json.
"""
import json, glob
import numpy as np
from multiprocessing import Pool
from fit_kg import knots_for, run_fit, LAMS
from kg import Engine
from lik import SN

CATS = ['BAO', 'Pantheon', 'Dovekie', 'Union']
DTS = ['exp', '0.5', '0.2', '0.1', '0.05', '0.02']


def subset(dt1, dt2):
    if dt1 == dt2 or dt1 == 'exp':
        return True
    if dt2 == 'exp':
        return False
    k1, k2 = knots_for(dt1), knots_for(dt2)
    return all(np.min(np.abs(k2 - k)) < 1e-9 for k in k1)


def task(args):
    np.seterr(all='ignore')
    cat, dt, lam, th_from, kn_from = args
    sn = None if cat == 'BAO' else SN(cat)
    kn = knots_for(dt)
    E = Engine(sn, kn)
    E.pen_w = 1e10                       # strong penalty: accepted fields have min p >= -1e-6
    if len(kn_from) == 1:
        s0 = np.r_[th_from[:4], np.full(len(kn), th_from[4])]
    else:
        s0 = np.r_[th_from[:4], np.interp(kn, kn_from, th_from[4:])]
    s0[4:] = np.clip(s0[4:], -lam, lam)
    v0, pen0 = E.chi2(s0[None])
    th, v, pen, nit = run_fit(E, s0, lam, maxiter=300)
    if pen > 1e10 * 1e-12 or v > v0[0]:
        th, v = s0, float(v0[0])
    return cat, dt, lam, th.tolist(), v


if __name__ == '__main__':
    R = {}
    for f in glob.glob('runs/kg_*_*.json'):
        d = json.load(open(f))
        if 'dt' not in d:
            continue
        for lam, r in d['results'].items():
            R[(d['cat'], d['dt'], float(lam))] = dict(chi2=r['chi2'], theta=r['theta'], src='ladder')
    for cat in CATS:                      # cheap rows with no monotonic ladder result: fill from subsets
        for dt in ('exp', '0.5'):
            for lam in LAMS:
                R.setdefault((cat, dt, float(lam)), dict(chi2=np.inf, theta=None, src='missing'))
    for it in range(4):
        jobs = []
        for (cat, dt, lam), cur in R.items():
            cands = [(v['chi2'], k) for k, v in R.items() if v['theta'] is not None and
                     k[0] == cat and k[2] <= lam and subset(k[1], dt) and k != (cat, dt, lam)]
            if not cands:
                continue
            best_v, best_k = min(cands)
            if best_v < cur['chi2'] - 1e-4:
                jobs.append((cat, dt, lam, np.array(R[best_k]['theta']), knots_for(best_k[1])))
        print('pass', it, 'repairs', len(jobs), flush=True)
        if not jobs:
            break
        with Pool(8) as pool:
            for cat, dt, lam, th, v in pool.imap_unordered(task, jobs):
                old = R[(cat, dt, lam)]['chi2']
                if v < old:
                    R[(cat, dt, lam)] = dict(chi2=v, theta=th, src=f'repair{it}')
                print(cat, dt, lam, 'old %.6f new %.6f' % (old, v), flush=True)
    out = {f'{c}|{d}|{l}': v for (c, d, l), v in R.items() if v['theta'] is not None}
    json.dump(out, open('runs/kg_final.json', 'w'), indent=1)
