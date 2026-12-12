import json, time, numpy as np
from lik import *
from kg import Engine
for cat in ['BAO','Pantheon']:
    sn = None if cat=='BAO' else SN(cat)
    cert = json.loads((RES/'certificates'/(cat+'.json')).read_text())
    r = cert['cases']['LCDM']['reference']
    E = Engine(sn, np.arange(0, 1.5001, 0.05))
    K = len(E.knots)
    th = np.r_[r['params'][:3], np.log(r['x0']), np.zeros(K)]
    t0=time.time(); v,pen = E.chi2(th[None]); print(cat,'LCDM engine',v[0],'ref',r['total'],'diff',v[0]-r['total'], f'{time.time()-t0:.2f}s')
    batch = np.repeat(th[None], 2*(K+4)+1, 0); t0=time.time(); E.chi2(batch); print('batch',len(batch),f'{time.time()-t0:.2f}s')
