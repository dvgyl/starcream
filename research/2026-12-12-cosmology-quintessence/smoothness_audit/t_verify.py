import json, time, numpy as np
from lik import *
from kg import Engine
from verify import verify
rng=np.random.default_rng(0)
for cat in ['Pantheon']:
    sn = SN(cat)
    r = json.loads((RES/'certificates'/(cat+'.json')).read_text())['cases']['LCDM']['reference']
    for dt,lmax,mode in [(0.05,1,'const'),(0.05,3,'const'),(0.02,50,'rand'),(0.02,10,'rand'),(0.5,5,'rand')]:
        kn=np.round(np.arange(0,1.5+1e-9,dt),10); E=Engine(sn,kn)
        lam = np.full(len(kn),lmax) if mode=='const' else rng.uniform(-0.3,1,len(kn))*lmax
        th=np.r_[r['params'][:3],np.log(r['x0'])-0.0,lam]
        v,pen,parts,S=E.chi2(th[None],want=True)
        t0=time.time(); V=verify(cat,sn,th,kn)
        print(dt,lmax,mode,'engine %.9f quad %.9f diff %.2e pen %.1e pmin %.2e lamrec %.3f w[%.3f,%.3f] dwdt %.2f x*/b* %.2e  %.1fs'%(v[0],V['chi2_quad'],v[0]-V['chi2_quad'],pen[0],V['p_min'],V['lam_rec_max'],V['w_min'],V['w_max'],V['dwdt_max'],V['xs_over_bs'],time.time()-t0),flush=True)
