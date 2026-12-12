"""Measure the ruler profile, the anchor cost, and the local-step thresholds."""
import json
import numpy as np
from scipy.linalg import cho_solve
from scipy.optimize import brentq
from likelihood import DATA, HERE, dump, load_samples, pantheon_raw
from order_fit import Ordered
from smooth_ladder import step_fit


def main():
    s=load_samples()['Pcal']; work=Ordered(s)
    order=json.loads((HERE/'order_fits.json').read_text())
    splits={}
    for key in ('free','fixed'):
        row=order[key]
        z=np.array(row['z']);t=np.array(row['t'])
        d=np.ones(len(s.z))
        d[~s.cal]=10**((t[np.searchsorted(z,s.z[~s.cal])]-row['M_B']-25)/5)
        a=s.split(d)
        a['independent_intercepts_plus_bao']=a['shape_chi2']+row['chi2_bao']
        splits[key]=a
    t,c=pantheon_raw()
    cal=t['IS_CALIBRATOR']==1
    yy=t['m_b_corr'][cal]-t['CEPH_DIST'][cal]
    ones=np.ones(len(yy));precision=np.linalg.solve(c[np.ix_(cal,cal)],ones)
    calmean=float(precision@yy/precision.sum());calerr=float(precision.sum()**-.5)
    free=order['free']['chi2'];center=order['free']['rd']
    grid={}
    def cost(r):
        if r not in grid:grid[r]=work.fit('fixed',r)['chi2']
        return grid[r]-free
    for r in [122,125,128,130,132,134,136,138,140,142,145,147,150]:cost(r)
    endpoints={}
    for delta in [1,4]:
        endpoints[str(delta)]=[brentq(lambda r:cost(r)-delta,122,center,xtol=3.e-5),
                               brentq(lambda r:cost(r)-delta,center,150,xtol=3.e-5)]
    step=json.loads((HERE/'steps.json').read_text())['Pcal']
    base=step['long_ruler']['chi2']
    step_limits={}
    for delta in [1,4]:
        zz=brentq(lambda z:step_fit(s,z,73)['chi2']-base-delta,0,.01,xtol=1.e-10)
        step_limits[str(delta)]=step_fit(s,zz,73.)
    cids=set(t['CID'])
    with (DATA/'des_dovekie_hd.csv').open() as f:
        des={v.split()[1] for v in f if v.startswith('SN:')}
    out=dict(calibrator_only_MB=calmean,calibrator_only_sigma=calerr,calibrator_rows=int(cal.sum()),
             calibrator_unique_SN=len(set(t['CID'][cal])),matched_DES_Pantheon_IDs=len(cids&des),
             minimum_flow_z=float(s.z[~s.cal].min()),splits=splits,rd_profile=sorted(grid.items()),
             rd_delta_chi2_crossings=endpoints,step_delta_chi2_crossings=step_limits,
             smooth_73=step_fit(s,3.,73.),
             endpoint_H_ratio=73/67,endpoint_equivalent_mag=5*np.log10(73/67))
    dump('ladder_checks.json',out)
    print('Calibrators',calmean,calerr,'ruler',endpoints,'step',
          [(k,v['zstep']) for k,v in step_limits.items()],flush=True)


if __name__=='__main__':main()
