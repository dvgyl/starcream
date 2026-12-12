"""Use shared numerical derivatives to propose points. Score each point with live CAMB."""
import argparse
import json
import numpy as np
from scipy.optimize import lsq_linear
import sky_audit as sc
from likelihood import HERE, dump

BANK=HERE/'sky_bank.npz'
META=HERE/'sky_points.json'
STANDARD=('none','axion','scalar','mixture','canonical_mix','canonical')


def signature(x,mode,zc):
    if x[9]<1.e-8: return ('canonical' if mode in ('canonical','canonical_mix') and
                              np.linalg.norm(x[10:12])>1.e-8 else 'none',0)
    return mode,zc


def evaluate(x, mode, zc, points, inputs, residuals):
    sig=signature(x,mode,zc)
    for i,t in enumerate(inputs):
        if tuple(points[i]['signature'])==sig and np.max(np.abs(t-x))<.0001: return i
    r, aux=sc.eval_point(x,mode,zc,4)
    parts=sc.sky.parts(r[:648])
    parts['tau_prior']=float(r[648]**2)
    point=dict(x=x.tolist(),signature=list(sig),parameters=dict(zip(sc.NAMES,map(float,sc.BASE+sc.SCALE*x))),
               parts=parts,**aux)
    points.append(point);inputs.append(x.copy());residuals.append(r.astype('float32'))
    np.savez_compressed(BANK,r=np.asarray(residuals))
    dump('sky_points.json',points)
    return len(points)-1


def cost(point,cat):
    return sum(point['parts'].values())+point['SN'][cat]['chi2']


def eligible(x,mode,zc,pt,active):
    if np.max(np.abs(x[[i for i in range(len(x)) if i not in active]]),initial=0)>1.e-6: return False
    if mode in ('canonical','canonical_mix') and min(x[10:12]) < -1.e-8: return False
    return tuple(pt['signature'])==signature(x,mode,zc)


def main(args):
    cols=sc.start_jac()
    points=json.loads(META.read_text()) if META.exists() else []
    xs=[np.array(p['x']) for p in points]
    rs=list(np.load(BANK)['r'][:len(points)]) if points else []
    outpath=HERE/'screen_fits.json'
    rows=json.loads(outpath.read_text()) if outpath.exists() else []
    evaluate(np.zeros(len(sc.BASE)),'none',4000,points,xs,rs)
    for cycle in range(args.rounds):
        for hh in args.h:
            fixed=None if hh=='free' else float(hh)
            for fam in args.families:
                ex,mode=sc.FAMILIES[fam]
                active=sc.COMMON+ex
                for zc in args.zc:
                    for cat in args.catalogs:
                        sel=sc.INDICES[cat]
                        good=[i for i,p in enumerate(points) if eligible(xs[i],mode,zc,p,active)]
                        def priority(i):
                            return cost(points[i],cat)+(0 if fixed is None else 30*(points[i]['H0']-fixed)**2)
                        best=min(good,key=priority)
                        x0=xs[best];r0=rs[best][sel].astype(float)
                        free=[i for i in active if fixed is None or i!=2]
                        # Learn a local derivative correction from direct spectra at nearby points.
                        j=cols['base'][sel].copy()
                        if mode in cols:j[:,9]=cols[mode][sel]
                        others=[i for i in good if i!=best and np.linalg.norm(xs[i]-x0)>.002]
                        others=sorted(others,key=lambda i:np.linalg.norm(xs[i]-x0))[:24]
                        if others:
                            dx=np.array([xs[i][active]-x0[active] for i in others]).T
                            dy=np.array([rs[i][sel].astype(float)-r0 for i in others]).T
                            weights=1/(.35+np.linalg.norm(dx,axis=0))**1.5
                            weighted=dx*weights
                            gram=weighted@dx.T+.12*np.eye(len(active))
                            adj=np.linalg.solve(gram,weighted).T
                            j[:,active]+=(dy-j[:,active]@dx)@adj
                        dx0=np.zeros(len(x0))
                        if fixed is not None:dx0[2]=(fixed-sc.BASE[2])/sc.SCALE[2]-x0[2]
                        base=r0+j@dx0
                        lo,hi=(sc.LOW-sc.BASE)/sc.SCALE,(sc.HIGH-sc.BASE)/sc.SCALE
                        if mode in ('canonical','canonical_mix'):lo[[10,11]]=0
                        # Allow the first move to a fixed-H0 surface to adjust the sound horizon.
                        radius=8. if abs(dx0[2])>.1 else (4. if cycle==0 else 1.8)
                        sub=j[:,free]
                        step=lsq_linear(np.vstack([sub,.11*np.eye(len(free))]),
                                np.r_[-base,np.zeros(len(free))],
                                bounds=(np.maximum((lo-x0)[free],-radius),np.minimum((hi-x0)[free],radius)),
                                method='bvls').x
                        trial=x0+dx0;trial[free]+=step;trial=np.clip(trial,lo,hi)
                        # Include the embedded simpler model if its direct cost is smaller.
                        if np.linalg.norm(step)>.025 or abs(dx0[2])>.001:
                            try:
                                evaluate(trial,mode,zc,points,xs,rs)
                            except (sc.camb.CAMBError,ValueError) as err:
                                print('Rejected',fam,str(err).splitlines()[-1],flush=True)
                        chosen=[i for i,p in enumerate(points) if eligible(xs[i],mode,zc,p,active) and
                                (fixed is None or abs(p['H0']-fixed)<1.e-6)]
                        if not chosen:continue
                        idx=min(chosen,key=lambda i:cost(points[i],cat))
                        key=(fam,cat,fixed,zc)
                        rows=[row for row in rows if (row['family'],row['catalog'],row['fixed_H0'],row['grid_zc'])!=key]
                        row=dict(family=fam,catalog=cat,fixed_H0=fixed,grid_zc=zc,point=idx,
                                 chi2=cost(points[idx],cat),**points[idx])
                        rows.append(row);dump('screen_fits.json',rows)
                        print(cycle,fam,cat,hh,zc,'H0',round(row['H0'],3),'rd',round(row['rdrag'],3),
                              'chi2',round(row['chi2'],3),'point',idx,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--families',nargs='+',choices=list(sc.FAMILIES),default=list(sc.FAMILIES))
    p.add_argument('--catalogs',nargs='+',choices=sc.CATALOGS,default=['Pcal','DES','Union','Pshape'])
    p.add_argument('--h',nargs='+',default=['free','73'])
    p.add_argument('--zc',nargs='+',type=int,default=[4000])
    p.add_argument('--rounds',type=int,default=2)
    main(p.parse_args())
