"""Calibrate the discrete ordering statistic in each physical response experiment."""
import argparse
import hashlib
import json

import numpy as np
from scipy.special import expit, ndtri, logsumexp
from scipy.stats import beta

from batchfit import Experiment
from charts import choose
from evidence import bayes
from observations import HERE, NAMES
from physics import FAMILIES, save_json
from response import BRANCHES, LENS, PRIORS, REGIMES, TAUS, key, solve_obs

NTOY = 5000
QUANTILES = [.025,.16,.5,.84,.975]
STATS = ("IO_NO","IO_0","NO_0")


def stable_seed(tag):
    return int(hashlib.sha256(("ordering-v1|"+tag).encode()).hexdigest()[:8],16)


def counts_interval(k,n):
    return [float(beta.ppf(.025,k,n-k+1)) if k else 0.,
            float(beta.ppf(.975,k+1,n-k)) if k<n else 1.]


def persist(name,obj):
    p=HERE/name
    tmp=p.with_suffix(".part")
    tmp.write_text(json.dumps(obj,separators=(",",":"),allow_nan=False)+"\n")
    tmp.replace(p)


def statistics(e,ys):
    zero,no,io=(e.fit(b,ys) for b in BRANCHES)
    return np.stack([io-no,io-zero,no-zero],axis=1)


def calibrate(e,profiles,tag,n=NTOY,generating_means=None,*,mixture_size=10000,force_mixture=False):
    obs=np.array([profiles["IO"]["chi2"]-profiles["NO"]["chi2"],
                  profiles["IO"]["chi2"]-profiles["zero"]["chi2"],
                  profiles["NO"]["chi2"]-profiles["zero"]["chi2"]])
    direct=statistics(e,e.obs[None,:])[0]
    if not np.allclose(direct,obs,atol=3.e-7,rtol=0):
        raise ArithmeticError(f"Observed solvers disagree for {tag}: {direct-obs}.")
    fitted={b:e.mean(b,profiles[b]) for b in ("IO","NO")}
    models=fitted if generating_means is None else generating_means
    diff=fitted["NO"]-fitted["IO"]
    unit=diff/max(1e-14,np.linalg.norm(diff))
    rows={}
    for b,mu in models.items():
        seed=stable_seed(tag+"|"+b)
        rng=np.random.default_rng(seed)
        z=rng.standard_normal((n,len(mu)))
        stats=statistics(e,mu+z)
        tail=stats>=obs[None,:]-1.e-10
        ks=tail.sum(axis=0)
        p=float(ks[0]/n)
        se=float(np.sqrt(p*(1-p)/n))
        row=dict(seed=seed,n=n,right_counts=ks.tolist(),
                 IO_NO_binomial_95=counts_interval(int(ks[0]),n),
                 quantiles=np.quantile(stats,QUANTILES,axis=0).T.round(7).tolist())
        # Tilt only the rare ordering tail. The Gaussian density ratio is known.
        shift=np.clip((e.obs-mu)@unit,0,7.)*unit
        if ks[0]<350 and np.linalg.norm(shift)>.35:
            z2=rng.standard_normal(z.shape)+shift
            ys=mu+z2
            large=e.fit("IO",ys)-e.fit("NO",ys)>=obs[0]-1.e-10
            def weights(zz):
                return 2*expit(.5*(shift@shift)-zz@shift)
            a=weights(z)*tail[:,0]
            c=weights(z2)*large
            p=float((a.mean()+c.mean())/2)
            se=float(np.sqrt((a.var(ddof=1)+c.var(ddof=1))/(4*n)))
            row["importance"]={"n":n,"shift":float(np.linalg.norm(shift)),"shifted_right_count":int(large.sum())}
            if p>0 and (force_mixture or se>.045*p):
                # Use the independent pilot to locate a second part of the rejection
                # region. Fresh draws from the known mixture give the reported estimate.
                adapt=(a@z+c@z2)/max(a.sum()+c.sum(),1.e-300)
                adapt=(adapt@e.perp)@e.perp.T
                diff=adapt-shift
                adapt=shift+diff*min(1.,2.5/max(np.linalg.norm(diff),1.e-15))
                centers=[np.zeros_like(mu),shift,adapt]
                scales=[1.,1.,1.14]
                block_n=mixture_size
                means=[];variances=[];counts=[]
                for center,width in zip(centers,scales):
                    zz=width*rng.standard_normal((block_n,len(mu)))+center
                    yy=mu+zz
                    ok=e.fit("IO",yy)-e.fit("NO",yy)>=obs[0]-1.e-10
                    norm2=np.einsum("ij,ij->i",zz,zz)
                    logratios=[.5*norm2-.5*np.sum((zz-v)**2,axis=1)/w**2-len(mu)*np.log(w)
                               for v,w in zip(centers,scales)]
                    vals=3*np.exp(-logsumexp(logratios,axis=0))*ok
                    means.append(float(vals.mean()));variances.append(float(vals.var(ddof=1)))
                    counts.append(int(ok.sum()))
                p=float(np.mean(means));se=float(np.sqrt(sum(variances)/block_n)/3)
                row["importance"]["independent_mixture"]={"n_per_component":block_n,"scales":scales,
                    "right_counts":counts,"conditional_mean_shift":np.round(adapt,8).tolist()}

        row.update(ordering_right_tail=p,se=se)
        rows[b]=row
    a,d=rows["IO"],rows["NO"]
    p,den=a["ordering_right_tail"],d["ordering_right_tail"]
    cls=p/den if den>0 else None
    serr=cls*np.hypot(a["se"]/p,d["se"]/den) if cls is not None and p>0 else None
    return dict(q=obs.tolist(),p_IO=p,p_NO=1-den,CLs=cls,CLs_se=serr,
                sigma_IO=float(-ndtri(p)) if 0<p<1 else None,nulls=rows)


def single(f,s,al,reg):
    ch,loc=choose(f,s,al,reg)
    prof=solve_obs(f,s,al,reg,ch)
    e=Experiment(f,s,al,reg,ch)
    # Paired depths share random numbers. The NO and IO simulations are independent.
    tag="|".join([f,s,al])
    sim=calibrate(e,prof,tag)
    bf=bayes(e,stable_seed(tag+"|evidence"))
    return dict(reference_tau=loc,branches=prof,odds=bf),sim


def run(families, refine=True):
    resfile=HERE/"summary.json"
    mcfile=HERE/"mc_calibration.json"
    res=json.loads(resfile.read_text()) if resfile.exists() else {"profiles":{}}
    mc=json.loads(mcfile.read_text()) if mcfile.exists() else {"statistic_order":list(STATS),
         "quantile_levels":QUANTILES,"draws_per_fitted_null":NTOY,"regimes":{}}
    if res.get("response_version") != 3 or mc.get("response_version") != 3:
        res={"response_version":3,"profiles":{}}
        mc={"response_version":3,"statistic_order":list(STATS),"quantile_levels":QUANTILES,
            "draws_per_fitted_null":NTOY,"regimes":{}}
    for f in families:
        for s in NAMES:
            for a in LENS:
                def add(reg):
                    k=key(f,s,a,reg)
                    if k not in res["profiles"] or k not in mc["regimes"]:
                        res["profiles"][k],mc["regimes"][k]=single(f,s,a,reg)
                    return mc["regimes"][k]["CLs"]
                for reg in REGIMES:
                    add(reg)
                if refine:
                    for left,right in zip(TAUS[:-1],TAUS[1:]):
                        pleft,pright=add(left),add(right)
                        if min(pleft,pright)<=.05<max(pleft,pright):
                            lo,hi=float(left),float(right)
                            for it in range(4):
                                mid=round((lo+hi)/2,7)
                                pm=add(f"{mid:.7f}")
                                if (pm<=.05)==(pleft<=.05):
                                    lo=mid
                                else:
                                    hi=mid
                persist("summary.json",res)
                persist("mc_calibration.json",mc)
                print(f,s,a,len(res["profiles"]),flush=True)


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("families",nargs="*",default=list(FAMILIES))
    args=p.parse_args()
    run(args.families)

