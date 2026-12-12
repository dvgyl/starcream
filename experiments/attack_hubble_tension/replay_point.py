"""Re-evaluate a stored cosmology from its physical CAMB coordinates."""
import argparse
import json
import numpy as np
import sky_audit as sc
from likelihood import HERE


def replay(key):
    prefix,n=key.split('-');i=int(n)
    if prefix=='main':p=json.loads((HERE/'sky_points.json').read_text())[i]
    elif prefix=='zc':
        p=[v for v in json.loads((HERE/'transition_points.json').read_text()) if 'error' not in v][i]
    else:raise ValueError('Use a main or zc point identifier from components.csv.')
    mode,zc=p['signature']
    r,info=sc.eval_point(np.asarray(p['x']),mode,zc or 4000,4)
    parts=sc.sky.parts(r[:648]);parts['tau_prior']=float(r[648]**2)
    delta=max(abs(parts[k]-p['parts'][k]) for k in parts)
    for k in sc.CATALOGS:delta=max(delta,abs(info['SN'][k]['chi2']-p['SN'][k]['chi2']))
    if delta>.003:raise ValueError(f'The largest component change is {delta:.6f}.')
    return dict(id=key,chi2_Pcal=sum(parts.values())+info['SN']['Pcal']['chi2'],H0=info['H0'],
                rd=info['rdrag'],S8=info['S8'],max_abs_component_change=delta,parts=parts,
                SN={k:info['SN'][k]['chi2'] for k in sc.CATALOGS})


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('point',nargs='+')
    for key in p.parse_args().point:print(json.dumps(replay(key),indent=2))
