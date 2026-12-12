"""Importance sample the live Plik bandpower likelihood with a flat mass prior."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.special import logsumexp
from spectra_profile import ROOT, BASE, SCALE, PRIORS, residual

MAX_MASS=.5
MIX=np.array([.50,.20,.30])
MASSES=[0,.030,.059,.080,.100,.140,.190]


def sample(batch,count):
    rng=np.random.default_rng(758349+batch)
    profiles=[]
    for m in MASSES:
        rows=json.loads((ROOT/f"spectra_{m:.3f}.json").read_text())
        profiles.append([np.r_[(r["pars"]-BASE)/SCALE,(r["cal"]-1)/.0025] for r in rows])
    profiles=np.asarray(profiles)
    j=np.load(ROOT/"spectra_jacobian.npy")
    covs=[]
    for mu,sd in PRIORS:
        a=np.zeros(7)
        a[5]=SCALE[5]/sd
        covs.append(np.linalg.inv(j.T@j+np.outer(a,a))*1.05**2)
    chol=np.linalg.cholesky(covs)
    norm=-3.5*np.log(2*np.pi)-np.log(chol.diagonal(axis1=1,axis2=2)).sum(axis=1)
    scales=np.array([.034,.085])
    rates=np.array([.80,.18])
    trunc=-np.expm1(-MAX_MASS/scales)
    draws=[]
    for _ in range(count):
        component=rng.choice(3,p=[*rates,.02])
        u=rng.random()
        mass=-scales[component]*np.log1p(-u*trunc[component]) if component<2 else u*MAX_MASS
        mq=.02/MAX_MASS+sum(rates*np.exp(-mass/scales)/(scales*trunc))
        centers=np.array([[np.interp(mass,MASSES,profiles[:,i,k]) for k in range(7)] for i in range(3)])
        i=rng.choice(3,p=MIX)
        x=centers[i]+chol[i]@rng.normal(size=7)
        z=np.linalg.solve(chol,(x-centers)[:,:,None])[:,:,0]
        logq=np.log(mq)+logsumexp(np.log(MIX)+norm-.5*(z*z).sum(axis=1))
        ob,oc,h,amp,ns,tau=BASE+SCALE*x[:6]
        if .005<ob<.1 and .001<oc<.99 and 20<h<100 and .01<tau<.8 and 1.61<amp+2*tau<3.91 and .8<ns<1.2:
            r=residual(x,mass)
            lchi=float(r@r)
            weights=[-.5*(lchi+((tau-mu)/sd)**2)-logq for mu,sd in PRIORS]
        else:
            weights=[None]*3
        draws.append([mass,*weights])
    (ROOT/f"posterior_batch_{batch:02d}.json").write_text(json.dumps(draws,separators=(",",":"))+"\n")


def summarize():
    files=sorted(ROOT.glob("posterior_batch_*.json"))
    draws=np.array([json.loads(f.read_text()) for f in files],float)
    def measure(data,i):
        m=data[:,0]
        lw=data[:,1+i]
        lw=np.where(np.isfinite(lw),lw,-np.inf)
        w=np.exp(lw-logsumexp(lw))
        order=np.argsort(m)
        q=np.interp(.95,np.cumsum(w[order])-.5*w[order],m[order])
        return float(q),float(1/(w@w)),float(w.max())
    result=[]
    for i,prior in enumerate(PRIORS):
        q,ess,maxw=measure(draws.reshape(-1,4),i)
        deleted=[measure(np.delete(draws,j,axis=0).reshape(-1,4),i)[0] for j in range(len(files))]
        err=float(np.std(deleted)*np.sqrt(len(files)-1))
        result.append(dict(prior=prior,upper95_eV=q,jackknife_se_eV=err,ESS=ess,max_weight=maxw,
                           draws=int(draws.shape[0]*draws.shape[1]),batches=len(files)))
    (ROOT/"posterior_summary.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("batch",nargs="?",type=int)
    p.add_argument("--count",type=int,default=32)
    a=p.parse_args()
    if a.batch is None:
        summarize()
    else:
        sample(a.batch,a.count)
