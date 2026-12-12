"""Test alternate transition redshifts with direct spectra at the same Hubble constant."""
import json
import numpy as np
import camb
import sky_audit as sc
import sky_screen as screen
from likelihood import HERE, dump


def tuned(origin,mode,zc,mass=None):
    x=np.array(origin['x'])
    if mass is not None:x[12]=(mass-sc.BASE[12])/sc.SCALE[12]
    if x[9]<.05:x[9]=.05/sc.SCALE[9]
    target=origin['theta100']
    def angle(frac):
        xx=x.copy();xx[9]=frac/sc.SCALE[9]
        with sc.cpu_slot():
            p=sc.configure(xx,mode,zc,1)
            return camb.get_background(p).get_derived_params()['thetastar']
    f0=x[9]*sc.SCALE[9]
    f1=min(.23,f0+.012) if f0<.215 else f0-.012
    trials=[]
    for f in (f0,f1):
        try: trials.append((f,angle(f)-target))
        except (camb.CAMBError,ValueError): pass
    for _ in range(3):
        if len(trials)<2 or abs(trials[-1][1])<.00006:break
        a,b=trials[-2:];div=b[1]-a[1]
        if abs(div)<1.e-9:break
        f=np.clip(b[0]-b[1]*(b[0]-a[0])/div,.005,.23)
        if min(abs(f-p[0]) for p in trials)<1.e-6:break
        try:trials.append((float(f),angle(f)-target))
        except (camb.CAMBError,ValueError):break
    if trials:x[9]=min(trials,key=lambda t:abs(t[1]))[0]/sc.SCALE[9]
    r,aux=sc.eval_point(x,mode,zc,4)
    parts=sc.sky.parts(r[:648]);parts['tau_prior']=float(r[648]**2)
    return dict(x=x.tolist(),signature=list(screen.signature(x,mode,zc)),parts=parts,
                parameters=dict(zip(sc.NAMES,map(float,sc.BASE+sc.SCALE*x))),
                background_theta_trials=trials,**aux)


def main():
    points=json.loads((HERE/'sky_points.json').read_text())
    path=HERE/'transition_points.json'
    results=json.loads(path.read_text()) if path.exists() else []
    for fam in ['scalar','axion','fluid_EDE_CPL','fluid_EDE_canonical','axion_mnu','scalar_mnu']:
        ex,mode=sc.FAMILIES[fam]
        for h in [73,72]:
            for cat in ['Pcal','DES','Union']:
                valid=[i for i,p in enumerate(points) if screen.eligible(np.array(p['x']),mode,4000,p,sc.COMMON+ex)
                       and p['parameters']['fde']>.004 and abs(p['H0']-h)<1.e-6]
                if not valid:continue
                idx=min(valid,key=lambda i:screen.cost(points[i],cat))
                cases=[(3000,None),(5000,None)]
                if fam in ('axion_mnu','scalar_mnu') and h==73 and cat=='Pcal':
                    cases.extend([(4000,.12),(4000,.24)])
                for zc,mass in cases:
                    key=[idx,mode,zc,mass]
                    if any(p['key']==key for p in results):continue
                    try:
                        p=tuned(points[idx],mode,zc,mass)
                        p.update(key=key,source_family=fam,source_catalog=cat);results.append(p)
                        print(fam,h,cat,zc,mass,p['rdrag'],screen.cost(p,'Pcal'),flush=True)
                    except (camb.CAMBError,ValueError) as exc:
                        results.append(dict(key=key,source_family=fam,source_catalog=cat,error=str(exc)))
                        print('Rejected',key,str(exc).splitlines()[-1],flush=True)
                    dump('transition_points.json',results)


if __name__=='__main__':main()
