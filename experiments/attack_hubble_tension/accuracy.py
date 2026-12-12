"""Recompute selected direct sky predictions at higher numerical accuracy."""
import argparse
import json
import numpy as np
from scipy.linalg import cholesky
from scipy.interpolate import CubicSpline
import camb
import sky_audit as sc
from sky_screen import eligible, cost
from likelihood import HERE, dump, white


def inspect(point,mode,zc,boost,dense):
    x=np.array(point['x'])
    pars=sc.configure(x,mode,zc,4)
    sc.sky.configure(pars,accuracy=4,boost=boost)
    pars.NonLinear=camb.model.NonLinear_both
    if dense:
        pars.DarkEnergy.npoints=8000;pars.DarkEnergy.min_steps_per_osc=20
        pars.DarkEnergy.integrate_tol=1.e-8
    b=camb.get_results(pars)
    inp,info=sc.sky.predictions(b)
    sky_r=sc.sky.residual(inp,(point['parameters']['cal']-1)/.0025)
    parts=sc.sky.parts(sky_r);parts['tau_prior']=((point['parameters']['tau']-.054)/.007)**2
    out={}
    grid=np.r_[0,np.geomspace(.0001,2.36,180)]
    curve=CubicSpline(grid,np.r_[299792.458/pars.H0,b.comoving_radial_distance(grid[1:])/grid[1:]])
    max_err=0.
    for name,s in sc.SAMPLES.items():
        direct=b.comoving_radial_distance(s.z)
        max_err=max(max_err,float(np.max(np.abs(5*np.log10(curve(s.z)*s.z/direct)))))
        r,_=s.profile(direct)
        out[name]=float(r@r)
    l=sc.sky.P['chol']
    wins=sc.sky.P['win'];hi=np.array([np.flatnonzero(v)[0]>=1200 for v in wins])
    mask=np.r_[hi,hi[:199],hi[:199]]
    rr=white(cholesky((l[mask]@l[mask].T),lower=True),(l@sky_r[32:645])[mask])
    zz=np.geomspace(500,20000,240)
    f=b.get_Omega('de',zz)
    return dict(boost=boost,dense_scalar=dense,parts=parts,sn=out,
                chi2_Pcal=sum(parts.values())+out['Pcal'],high_ell_ge1200_chi2=float(rr@rr),
                high_ell_ge1200_bins=int(mask.sum()),max_interpolation_mag=max_err,
                de_fraction_at_zc=float(b.get_Omega('de',zc)),grid_peak_z=float(zz[np.argmax(f)]),
                grid_peak_fraction=float(max(f)),**info)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--families',nargs='+',default=['LCDM','scalar','axion','Neff_YHe_CPL','fluid_EDE_CPL'])
    p.add_argument('--zc',type=int,default=4000)
    p.add_argument('--dense-scalar',action='store_true')
    a=p.parse_args()
    pts=json.loads((HERE/'sky_points.json').read_text())
    path=HERE/'accuracy_checks.json';results=json.loads(path.read_text()) if path.exists() else {}
    for family in a.families:
        extra,mode=sc.FAMILIES[family]
        inds=[i for i,pt in enumerate(pts) if eligible(np.array(pt['x']),mode,a.zc,pt,sc.COMMON+extra)
               and (family=='LCDM' or abs(pt['H0']-73)<1.e-6)]
        idx=min(inds,key=lambda i:cost(pts[i],'Pcal'))
        key=f'{family}_{a.zc}_{idx}'
        runs=results.get(key,dict(point=idx,family=family,stored_Pcal=cost(pts[idx],'Pcal'),checks=[]))
        configs=[(1.,False),(1.4,False)]
        if family=='scalar' and a.dense_scalar: configs.append((1.4,True))
        for boost,dense in configs:
            if any(r['boost']==boost and r['dense_scalar']==dense for r in runs['checks']):continue
            try:
                with sc.cpu_slot():row=inspect(pts[idx],mode,a.zc,boost,dense)
            except (ValueError,camb.CAMBError) as exc:
                row=dict(boost=boost,dense_scalar=dense,error=str(exc))
            runs['checks'].append(row);results[key]=runs;dump('accuracy_checks.json',results)
            print(key,boost,dense,row.get('chi2_Pcal'),row.get('de_fraction_at_zc'),row.get('error'),flush=True)
