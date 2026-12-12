"""Check the common scalar example and each Lambda-CDM reference at higher accuracy."""
import json
import numpy as np
import sky_audit as sc
from sky_screen import eligible, cost
from accuracy import inspect
from likelihood import HERE, dump

if __name__=='__main__':
    pts=json.loads((HERE/'sky_points.json').read_text())
    data=json.loads((HERE/'accuracy_checks.json').read_text())
    record=next(v for v in data.values() if v['family']=='scalar' and
                any(r['dense_scalar'] and 'error' not in r for r in v['checks']))
    scalar=next(r for r in record['checks'] if r['dense_scalar'] and 'error' not in r)
    ids=[i for i,p in enumerate(pts) if eligible(np.array(p['x']),'none',4000,p,sc.COMMON)]
    out={}
    for cat in sc.CATALOGS:
        idx=min(ids,key=lambda i:cost(pts[i],cat))
        if cat=='Pcal':
            ref=next(v for v in data.values() if v['family']=='LCDM' and v['point']==idx)
            high=next(r for r in ref['checks'] if r['boost']==1.4)
        else:
            with sc.cpu_slot(): high=inspect(pts[idx],'none',4000,1.4,False)
        diff=(sum(scalar['parts'].values())+scalar['sn'][cat]-
              sum(high['parts'].values())-high['sn'][cat])
        out[cat]=dict(scalar_point=record['point'],reference_point=idx,delta_chi2=diff,
                      scalar_SN=scalar['sn'][cat],reference_SN=high['sn'][cat],
                      scalar_ell_ge1200=scalar['high_ell_ge1200_chi2'],
                      reference_ell_ge1200=high['high_ell_ge1200_chi2'])
        dump('cross_accuracy.json',out)
        print(cat,diff,flush=True)
