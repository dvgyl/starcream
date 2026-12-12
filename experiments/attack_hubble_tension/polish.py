"""Refine selected sky likelihoods with local CAMB derivatives and direct line searches."""
import argparse
import json
import numpy as np
from scipy.optimize import lsq_linear
import sky_audit as sc
import sky_screen as screen
from likelihood import HERE, dump

HLOCAL,SIGLOCAL=73.04,1.04


def read_bank():
    points=json.loads(screen.META.read_text())
    rs=list(np.load(screen.BANK)['r'][:len(points)])
    return points,[np.array(p['x']) for p in points],rs


def score(p,cat,local):
    return screen.cost(p,cat)+(((p['H0']-HLOCAL)/SIGLOCAL)**2 if local else 0.)


def optimize(args):
    pts,xs,rs=read_bank()
    path=HERE/'polish_fits.json'
    rows=json.loads(path.read_text()) if path.exists() else []
    for family in args.families:
        ex,mode=sc.FAMILIES[family];active=sc.COMMON+ex
        lo,hi=(sc.LOW-sc.BASE)/sc.SCALE,(sc.HIGH-sc.BASE)/sc.SCALE
        if mode in ('canonical','canonical_mix'):lo[[10,11]]=0
        for zc in args.zc:
            for hh in args.h:
                h=None if hh=='free' else float(hh)
                def candidates():
                    return [i for i,p in enumerate(pts) if screen.eligible(xs[i],mode,zc,p,active)
                            and (h is None or abs(p['H0']-h)<1.e-6)]
                if zc!=4000:
                    # Transfer measured endpoint candidates to the new transition redshift.
                    for c in args.catalogs:
                        other=[i for i,p in enumerate(pts) if screen.eligible(xs[i],mode,4000,p,active)
                              and (h is None or abs(p['H0']-h)<1.e-6)]
                        if other:
                            idx=min(other,key=lambda i:score(pts[i],c,args.local))
                            screen.evaluate(xs[idx],mode,zc,pts,xs,rs)
                cand=candidates()
                if not cand:continue
                refcat=args.catalogs[0]
                iref=min(cand,key=lambda i:score(pts[i],refcat,args.local))
                free=[i for i in active if h is None or i!=2]
                jac=sc.jacobian(xs[iref],mode,zc,free,accuracy=4)
                for cat in args.catalogs:
                    idx=min(candidates(),key=lambda i:score(pts[i],cat,args.local));start=idx
                    sel=sc.INDICES[cat]
                    j=jac[sel][:,free].copy()
                    if args.local:
                        grad=np.zeros(len(free))
                        if 2 in free:grad[free.index(2)]=sc.SCALE[2]/SIGLOCAL
                        j=np.vstack([j,grad])
                    def resid(k):
                        a=rs[k][sel].astype(float)
                        return np.r_[a,(pts[k]['H0']-HLOCAL)/SIGLOCAL] if args.local else a
                    radius=2.6
                    for it in range(args.iterations):
                        x=xs[idx];r=resid(idx)
                        lb=np.maximum((lo-x)[free],-radius)
                        ub=np.minimum((hi-x)[free],radius)
                        d=lsq_linear(np.vstack([j,.05*np.eye(len(free))]),np.r_[-r,np.zeros(len(free))],
                                     bounds=(lb,ub),method='bvls').x
                        if float(r@r-(r+j@d)@(r+j@d))<.0015:break
                        accepted=False
                        for fract in (1.,.34,.09):
                            trial=x.copy();trial[free]+=fract*d;trial=np.clip(trial,lo,hi)
                            try:
                                k=screen.evaluate(trial,mode,zc,pts,xs,rs)
                            except (sc.camb.CAMBError,ValueError) as err:
                                print('Rejected',family,str(err).splitlines()[-1],flush=True);continue
                            if score(pts[k],cat,args.local)<score(pts[idx],cat,args.local)-.0003:
                                dx=(xs[k]-x)[free];yy=resid(k)
                                j+=np.outer(yy-r-j@dx,dx)/(dx@dx)
                                idx=k;accepted=True
                                radius=min(3.,max(.1,radius*(1.3 if fract==1 else .6)))
                                break
                        if not accepted:break
                    row=dict(family=family,catalog=cat,fixed_H0=h,grid_zc=zc,local_prior=args.local,
                             point=idx,start_point=start,chi2=score(pts[idx],cat,args.local),**pts[idx])
                    key=lambda v:(v['family'],v['catalog'],v['fixed_H0'],v['grid_zc'],v['local_prior'])
                    rows=[v for v in rows if key(v)!=key(row)];rows.append(row)
                    dump('polish_fits.json',rows)
                    print(family,cat,h,zc,'local',args.local,round(row['H0'],4),round(row['chi2'],4),
                          'point',idx, 'gain',round(score(pts[start],cat,args.local)-row['chi2'],3),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--families',nargs='+',choices=list(sc.FAMILIES),required=True)
    p.add_argument('--catalogs',nargs='+',choices=sc.CATALOGS,default=['Pshape','DES','Union','Pcal'])
    p.add_argument('--zc',nargs='+',type=int,default=[4000])
    p.add_argument('--h',nargs='+',default=['free'])
    p.add_argument('--local',action='store_true')
    p.add_argument('--iterations',default=5,type=int)
    optimize(p.parse_args())
