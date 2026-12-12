"""Generate each null from the live Boltzmann sky at the constrained response fit."""
import hashlib
import json

import numpy as np

from batchfit import Experiment
from calibration import calibrate, persist, single, stable_seed
from evidence import bayes
from charts import choose
from observations import HERE, NAMES, select
from physics import FAMILIES, box, evaluate
from response import LENS, PRIORS, REGIMES, TAUS, key, load_sample, mass_offset, solve_obs


def physical(x,f,b,m):
    args=dict(x=np.asarray(x,dtype=float).tolist(),family=f,branch=b,m0=float(m),
              degenerate=False,boost=1.,tests=False)
    h=hashlib.sha256(json.dumps(args,sort_keys=True).encode()).hexdigest()[:26]
    path=HERE/"samples"/(h+".npz")
    if path.exists():
        r,_,meta=load_sample(path.name)
    else:
        r,meta=evaluate(**args)
    return r,meta,hashlib.sha256(np.asarray(r,dtype="<f8").tobytes()).hexdigest()


def recentered_chart(chart,vectors,params):
    anchor,jac,nodes=chart
    offsets={b:arr+vectors[b]-mass_offset(arr,b,params[b]["m0"])-jac@(np.array(params[b]["x"])-anchor)
             for b,arr in nodes.items()}
    return anchor,jac,offsets


def run():
    summary=json.loads((HERE/"summary.json").read_text())
    mc=json.loads((HERE/"mc_calibration.json").read_text())
    prof=summary["profiles"]
    cases=mc.setdefault("physical_sky_regimes",{})
    path=HERE/"physical_grid.json"
    points=json.loads(path.read_text()) if path.exists() else {}
    for f in FAMILIES:
        for s in NAMES:
            for al in LENS:
                def add(reg):
                    k=key(f,s,al,reg)
                    if k not in prof or k not in mc["regimes"]:
                        prof[k],mc["regimes"][k]=single(f,s,al,reg)
                    if k in cases and k in points:
                        return cases[k]["CLs"]
                    ch,_=choose(f,s,al,reg)
                    e=Experiment(f,s,al,reg,ch)
                    params=prof[k]["branches"]
                    means={};details={};vectors={}
                    for b in ("IO","NO","zero"):
                        row=params[b]; x=np.clip(row["x"],*box(f))
                        r,meta,digest=physical(x,f,b,row["m0"])
                        vectors[b]=r
                        if b!="zero": means[b]=e.physical_mean(r,meta["tau"])
                        rr=select(r,s)
                        chi=rr@rr
                        if reg in PRIORS:
                            mu,sd=PRIORS[reg];chi+=((meta["tau"]-mu)/sd)**2
                        details[b]=dict(H0=meta["H0"],tau=meta["tau"],m0=row["m0"],Alens=meta["Alens"],
                                direct_chi2=float(chi),recovered_massive_eV=meta["recovered_massive_eV"],
                                residual_sha256=digest,projected_mean=e.physical_mean(r,meta["tau"]).tolist())
                    cases[k]=calibrate(e,params,"|".join([f,s,al]),generating_means=means)
                    corrected=recentered_chart(ch,vectors,params)
                    cp=solve_obs(f,s,al,reg,corrected)
                    ce=Experiment(f,s,al,reg,corrected)
                    generators={b:ce.physical_mean(vectors[b],details[b]["tau"]) for b in ("IO","NO")}
                    alt=calibrate(ce,cp,"|".join([f,s,al]),generating_means=generators)
                    scores={b:row["direct_chi2"] for b,row in details.items()}
                    points[k]=dict(branches=details,direct_at_response_q=scores["IO"]-scores["NO"],
                        direct_IO_0=scores["IO"]-scores["zero"],direct_NO_0=scores["NO"]-scores["zero"],
                        recentered={v:alt[v] for v in ("q","p_IO","CLs","CLs_se","sigma_IO")},
                        recentered_odds=bayes(ce,stable_seed("|".join([f,s,al,"evidence"]))))
                    # Persist both fits and nulls at short intervals. A retry can reuse completed skies.
                    if len(points)%8==0:
                        persist("summary.json",summary);persist("physical_grid.json",points);persist("mc_calibration.json",mc)
                    return cases[k]["CLs"]
                candidates=[k.rsplit("|",1)[-1] for k in list(prof) if k.startswith("|".join([f,s,al,""]))]
                for reg in dict.fromkeys([*REGIMES,*candidates]):add(reg)
                for left,right in zip(TAUS[:-1],TAUS[1:]):
                    pleft,pright=add(left),add(right)
                    if min(pleft,pright)<=.05<max(pleft,pright):
                        lo,hi=float(left),float(right)
                        for it in range(4):
                            mid=round((lo+hi)/2,7)
                            p=add(f"{mid:.7f}")
                            if (p<=.05)==(pleft<=.05):lo=mid
                            else:hi=mid
                persist("summary.json",summary);persist("physical_grid.json",points);persist("mc_calibration.json",mc)
                print("Physical-null grid",f,s,al,len(points),flush=True)


if __name__=="__main__":
    run()

