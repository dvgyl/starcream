"""Backward field excursion for every Klein-Gordon optimum (exact solve_ivp solution, dense sampling).

dphi_back = max over the trajectory of (running max of phi) - phi, in reduced Planck units.
Zero means a strictly monotonic field, so V(phi) is single-valued. Output: runs/backstep.json.
"""
import json
import numpy as np
from multiprocessing import Pool
from fit_kg import knots_for
from verify import KGHistory


def task(item):
    key, r = item
    cat, dt, lam = key.split('|')
    th = np.array(r['theta']); kn = knots_for(dt)
    h = KGHistory(*th[:4], kn, th[4:])
    phis = []
    for lo, hi, sol in sorted(h.parts, key=lambda x: -x[1]):        # past -> today
        N = np.linspace(-hi, -lo, 20001)
        phis.append(sol(N)[2])
    phi = np.concatenate(phis)
    back = float(np.max(np.maximum.accumulate(phi) - phi))
    return key, dict(dphi_back=back, dphi_total=float(phi[-1] - phi[0]))


if __name__ == '__main__':
    V = json.load(open('runs/verified.json'))
    with Pool(8) as p:
        out = dict(p.map(task, list(V['kg'].items())))
    json.dump(out, open('runs/backstep.json', 'w'), indent=1)
    b = sorted(out.items(), key=lambda x: -x[1]['dphi_back'])
    for k, v in b[:12]:
        print(k, '%.2e' % v['dphi_back'], 'total %.3f' % v['dphi_total'])
