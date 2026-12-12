"""Describe the best slope-capped solutions: lam(t) knots, w(z), H0, Omega_X, field excursion. Output: runs/describe.json."""
import json
import numpy as np
from lik import SN
from kg import Engine
from fit_kg import knots_for

S = json.load(open('smooth_curves.json'))
B = json.load(open('runs/backstep.json'))
out = {}
ZS = [0.0, 0.1, 0.2, 0.295, 0.4, 0.51, 0.706, 0.93, 1.32, 1.48, 2.33]
for cat in ['BAO', 'Pantheon', 'Dovekie', 'Union']:
    sn = None if cat == 'BAO' else SN(cat)
    out[cat] = {}
    rows = [(l, v['best_dt']) for l, v in S['slope_cap'][cat].items() if l != 'inf'] + [('exp', 'exp')]
    for l, dt in rows:
        key_l = '1.0' if l == 'exp' else l
        th = np.array(S['slope_cap_grid'][cat][dt][key_l]['theta'])
        kn = knots_for(dt)
        E = Engine(sn, kn)
        v, pen, parts, sol = E.chi2(th[None], want=True)
        T = E.T; X = sol['X'][0]; Bn = sol['B'][0]; P = sol['P'][0]
        g = (Bn + X) * P * P / X
        w = g / 3 - 1
        wz = {z: float(np.interp(np.log1p(z), T, w)) for z in ZS}
        out[cat][l] = dict(dt=dt, chi2_engine=float(v[0]), H0=parts[0]['H0'], Omega_X0=float(X[0] / (Bn[0] + X[0])),
                           w_of_z=wz, lam_knots=th[4:].round(3).tolist(), knots=kn.tolist(),
                           omega_b=th[0], omega_c=th[1], mnu=th[2],
                           dphi_back=B.get(f'{cat}|{dt}|{key_l}', {}).get('dphi_back'),
                           dphi_total=B.get(f'{cat}|{dt}|{key_l}', {}).get('dphi_total'))
        print(cat, l, dt, 'chi2 %.3f H0 %.2f Om_X %.3f' % (v[0], parts[0]['H0'], X[0] / (Bn[0] + X[0])),
              'w(z):', ' '.join('%.2f' % wz[z] for z in ZS), '| mnu %.3f' % th[2])
        if l in ('2.0', 'exp'):
            print('   lam knots', th[4:].round(2).tolist())
json.dump(out, open('runs/describe.json', 'w'), indent=1)
