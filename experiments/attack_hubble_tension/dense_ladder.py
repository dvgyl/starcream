"""Refine feasible log-H histories using derivatives of the full distance likelihood."""
import json
import numpy as np
from scipy.linalg import cho_solve
from scipy.optimize import minimize
from likelihood import C_LIGHT, HERE, bao_vector, dump, load_bao, load_samples
from smooth_ladder import MAG, exprel


def refine(s,prec,old,knots):
    zb,kind,y,cb=load_bao();pb=np.linalg.inv(cb);z=np.r_[s.z,zb]
    qidx=np.clip(np.searchsorted(knots,z,side='right')-1,0,len(knots)-2)
    lengths=np.diff(knots);dt=z-knots[qidx];u=dt/lengths[qidx]
    K=old['K'];n=len(s.z);m=len(lengths)
    w1=prec.sum(axis=0);weight=w1.sum()
    oldk=np.array(old['knots'])
    ix=np.searchsorted(oldk,(knots[:-1]+knots[1:])/2)-1
    start=np.r_[old['x'][:2],np.array(old['x'][2:])[ix]*lengths]
    def evaluate(x,meta=False):
        h=73*np.exp(x[0]);rd=145*np.exp(x[1]);delta=x[2:]
        q=C_LIGHT/h*np.exp(-np.r_[0,np.cumsum(delta)[:-1]])
        v,vp=exprel(-delta);part,dp=exprel(-delta[qidx]*u)
        dc=np.r_[0,np.cumsum(q*lengths*v)]
        d=dc[qidx]+q[qidx]*dt*part;dh=q[qidx]*np.exp(-delta[qidx]*u)
        e=np.where(s.cal,s.cep,25+MAG*np.log((1+s.hel)*d[:n]))-s.obs
        mb=-float(w1@e)/weight
        e+=mb;w=prec@e
        pred=bao_vector(zb,kind,d[n:]/rd,dh[n:]/rd);ed=pred-y
        wb=pb@ed
        chi=float(w@e+wb@ed)
        if meta:
            return dict(K=K,knots=knots.tolist(),x=np.r_[x[:2],delta/lengths].tolist(),chi2=chi,
                        H0=float(h),rd=float(rd),M_B=mb,sn=float(w@e),bao=float(wb@ed),
                        **s.split(d[:n]))
        gb=2*pred*wb
        gD=np.r_[np.where(s.cal,0,2*MAG*w),np.select([kind=='DM',kind=='DH'],[gb,0],2*gb/3)]
        gq=np.r_[np.zeros(n),np.select([kind=='DH',kind=='DM'],[gb,0],gb/3)]
        def grouped(weights):return np.bincount(qidx,weights=weights,minlength=m)
        def later(a):return np.r_[np.cumsum(a[:0:-1])[::-1],0.]
        gd=gD/d
        grad=-(later(grouped(gD+gq)))+(dc[1:]-q*lengths*vp)*later(grouped(gd))
        grad-=q*lengths*grouped(gd*u*u*dp)+grouped(gq*u)
        return chi,np.r_[-np.sum(gD+gq),-gb.sum(),grad]
    bounds=[(0,.45),(0,.45)]+list(zip(-K*lengths,K*lengths))
    res=minimize(evaluate,start,jac=True,bounds=bounds,method='L-BFGS-B',
                 options={'maxiter':650,'ftol':2.e-11,'gtol':1.e-6,'maxcor':25})
    row=evaluate(res.x,True)
    row.update(nfev=res.nfev,converged=bool(res.success))
    return row


if __name__=='__main__':
    s=load_samples()['Pcal'];p=cho_solve((s.factor,True),np.eye(len(s.z)),check_finite=False)
    path=HERE/'smooth_fits.json';sets=json.loads(path.read_text())
    source=sets['fine']
    for tag,stride in [('dense',17),('denser',6)]:
        initial=source;source=[]
        for i,old in enumerate(initial):
            knots=np.unique(np.r_[old['knots'],np.unique(s.z[~s.cal])[::stride]])
            row=refine(s,p,old,knots);source.append(row if row['chi2']<=old['chi2'] else old)
            print(tag,row['K'],len(knots),row['chi2'],row['nfev'],flush=True)
        sets[tag]=source;dump('smooth_fits.json',sets)
