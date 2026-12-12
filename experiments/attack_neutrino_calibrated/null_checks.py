"""Check other physical null masses and remove the numerical CPL endpoint bounds."""
import json

import numpy as np
from scipy.optimize import lsq_linear
from scipy.stats import beta

from batchfit import Experiment
from calibration import calibrate, persist, stable_seed
from charts import choose
from evidence import bayes
from observations import HERE, NAMES
from physical_grid import physical, recentered_chart
from physics import FAMILIES, box
from response import LENS, REGIMES, TAUS, key, mass_offset, solve_obs


def physical_null(e, f, b, x, m, baseline, recorded):
    if abs(m-baseline["m0"])<1.e-10 and np.max(abs(x-np.array(baseline["x"])))<1.e-8:
        return np.array(recorded["projected_mean"]),recorded["H0"],recorded["residual_sha256"]
    r,meta,digest=physical(x,f,b,m)
    return e.physical_mean(r,meta["tau"]),meta["H0"],digest


def all_scale_chart(original):
    origin,j,raw=original
    ref=origin.copy();ref[8]-=origin[9]
    jac=j.copy();jac[:,9]+=j[:,8]
    return ref,jac,raw


def all_scale_factors(observed,grid):
    # For CPL, w(a) >= -1 for every a > 0 requires 1+w(0) >= 0 and -wa >= 0.
    f="nonphantom"
    path=HERE/"all_scale_factors_CPL.json"
    out=json.loads(path.read_text()) if path.exists() else {}
    for s in NAMES:
        for a in LENS:
            def add(t):
                k=key(f,s,a,t)
                if k in out: return out[k]["CLs"]
                original,_=choose(f,s,a,t)
                changed=all_scale_chart(original)
                e=Experiment(f,s,a,t,changed,open_cpl_endpoints=True)
                fit=solve_obs(f,s,a,t,changed,open_cpl_endpoints=True)
                saved=observed.get(k)
                rot=None
                if saved is not None:
                    previous=Experiment(f,s,a,t,original)
                    transform=previous.basis.T@e.basis
                    if np.max(abs(previous.basis@transform-e.basis))<1.e-8 and np.max(abs(previous.reference-e.reference))<1.e-10:
                        rot=transform
                gen={};points={}
                for b in ("IO","NO","zero"):
                    row=fit[b]
                    x=np.array(row["x"]);x[8]+=x[9]
                    x=np.clip(x,*box(f,open_cpl_endpoints=True))
                    old=None if saved is None else saved["branches"][b]
                    if rot is not None and abs(row["m0"]-old["m0"])<1.e-10 and np.max(abs(x-old["x"]))<1.e-8:
                        prior=grid[k]["branches"][b]
                        mean=np.array(prior["projected_mean"])@rot
                        hh,digest=prior["H0"],prior["residual_sha256"]
                    else:
                        r,meta,digest=physical(x,f,b,row["m0"])
                        mean=e.physical_mean(r,meta["tau"]);hh=meta["H0"]
                    if b!="zero":gen[b]=mean
                    points[b]=dict(x=x.tolist(),H0=hh,m0=row["m0"],tau=row["tau"],Alens=row["Alens"],
                                   w0=x[8]-1,wa=x[9]-x[8],chi2=row["chi2"],residual_sha256=digest)
                sim=calibrate(e,fit,"|".join([f,s,a,"all-a"]),generating_means=gen)
                evidence=bayes(Experiment(f,s,a,t,changed),stable_seed("|".join([f,s,a,"all-a-evidence"])))
                out[k]=dict(**sim,branches=points,odds=evidence)
                if len(out)%16==0:persist(path.name,out)
                return out[k]["CLs"]
            prior_regs=[k.split("|")[-1] for k in observed if k.startswith("|".join([f,s,a,""]))]
            for t in dict.fromkeys([*REGIMES,*prior_regs]):add(t)
            for left,right in zip(TAUS[:-1],TAUS[1:]):
                pleft,pright=add(left),add(right)
                if (pleft<.05)==(pright<.05):continue
                lo,hi=float(left),float(right)
                for _ in range(4):
                    mid=round((lo+hi)/2,7)
                    if (add(f"{mid:.7f}")<.05)==(pleft<.05):lo=mid
                    else:hi=mid
            persist(path.name,out)
            print("Non-phantom CPL for all positive scale factors",s,a,len(out),flush=True)


def precision_at_decisions(observed):
    primary=json.loads((HERE/"mc_calibration.json").read_text())["physical_sky_regimes"]
    chosen={key("nonphantom","Dovekie","fixed","0.040"),key("canonical","Union3.1","fixed","0.055"),
            key("canonical","Dovekie","fixed","0.055")}
    for f in FAMILIES:
        for s in NAMES:
            for a in LENS:
                prefix="|".join([f,s,a,""])
                fixed=[k for k in primary if k.startswith(prefix) and k[len(prefix):][0].isdigit()]
                if min(primary[k]["CLs"] for k in fixed)<.05<max(primary[k]["CLs"] for k in fixed):
                    chosen.add(min(fixed,key=lambda k:abs(primary[k]["CLs"]-.05)))
    path=HERE/"threshold_precision.json"
    out=json.loads(path.read_text()) if path.exists() else {}
    for k in sorted(chosen):
        if k in out:continue
        f,s,a,t=k.split("|"); ch,_=choose(f,s,a,t)
        fit=observed[k]["branches"]
        vec={b:physical(np.clip(v["x"],*box(f)),f,b,v["m0"])[0] for b,v in fit.items()}
        adjusted=recentered_chart(ch,vec,fit)
        row={}
        for name,model,pars in [("primary",ch,fit),("recentered",adjusted,solve_obs(f,s,a,t,adjusted))]:
            e=Experiment(f,s,a,t,model)
            means={b:e.physical_mean(vec[b],fit[b]["tau"]) for b in ("IO","NO")}
            row[name]=calibrate(e,pars,k+"|precision",n=10000,generating_means=means,mixture_size=60000,force_mixture=True)
        out[k]=row
        persist(path.name,out)
    print("High-precision threshold checks",len(out),flush=True)


def future_threshold_precision(cases):
    # This low-depth case lies at the decision boundary in the all-future fit.
    f,s,a,t="nonphantom","Dovekie","fixed","0.040"
    k=key(f,s,a,t);v=cases[k]
    if "threshold_precision" in v:return
    original,_=choose(f,s,a,t);ch=all_scale_chart(original)
    fit=solve_obs(f,s,a,t,ch,open_cpl_endpoints=True)
    vectors={b:physical(row["x"],f,b,row["m0"])[0] for b,row in v["branches"].items()}
    moved=recentered_chart(ch,vectors,fit)
    out={}
    for name,chart,rows in [("primary",ch,fit),("recentered",moved,solve_obs(f,s,a,t,moved,open_cpl_endpoints=True))]:
        e=Experiment(f,s,a,t,chart,open_cpl_endpoints=True)
        means={b:e.physical_mean(vectors[b],v["branches"][b]["tau"]) for b in ("IO","NO")}
        out[name]=calibrate(e,rows,k+"|future-precision",n=10000,generating_means=means,mixture_size=60000,force_mixture=True)
    v["threshold_precision"]=out


def run():
    observed=json.loads((HERE/"summary.json").read_text())["profiles"]
    grid=json.loads((HERE/"physical_grid.json").read_text())
    endpoint_file=HERE/"cpl_endpoint_checks.json"
    endpoints=json.loads(endpoint_file.read_text()) if endpoint_file.exists() else {}
    for k,case in observed.items():
        f,s,a,t=k.split("|")
        if f not in ("crossing","nonphantom") or k in endpoints:
            continue
        chart,_=choose(f,s,a,t)
        fit=solve_obs(f,s,a,t,chart,open_cpl_endpoints=True)
        e=Experiment(f,s,a,t,chart,open_cpl_endpoints=True)
        gen={}
        for b in ("IO","NO"):
            row=fit[b]
            x=np.clip(row["x"],*box(f,open_cpl_endpoints=True))
            gen[b],_,_=physical_null(e,f,b,x,row["m0"],case["branches"][b],grid[k]["branches"][b])
        sim=calibrate(e,fit,"|".join([f,s,a]),generating_means=gen)
        endpoints[k]=dict(q=sim["q"],p_IO=sim["p_IO"],CLs=sim["CLs"],CLs_se=sim["CLs_se"],
                          nulls=sim["nulls"],unbounded_fits={b:dict(m0=v["m0"],x=v["x"]) for b,v in fit.items()})
        if len(endpoints)%24==0: persist(endpoint_file.name,endpoints)
    persist(endpoint_file.name,endpoints)
    print("CPL profiles with open endpoint bounds",len(endpoints),flush=True)

    mass_file=HERE/"physical_null_mass_checks.json"
    checks=json.loads(mass_file.read_text()) if mass_file.exists() else {}
    masses=(0.,.02,.06,.15)
    for f in FAMILIES:
        for s in NAMES:
            for a in LENS:
                t="0.040"
                k=key(f,s,a,t)
                if k in checks: continue
                chart,_=choose(f,s,a,t)
                e=Experiment(f,s,a,t,chart)
                fits=observed[k]["branches"]
                group=[]
                for m in masses:
                    gen={};points={}
                    for b in ("IO","NO"):
                        rhs=e.obs-mass_offset(e.loc[b],b,m)
                        fit=lsq_linear(e.J,rhs,bounds=(e.lo,e.hi),method="bvls",tol=1.e-11)
                        x=e.x.copy();x[e.free]+=fit.x
                        for i,h in e.held.items(): x[i]=h
                        x=np.clip(x,*box(f))
                        gen[b],h0,digest=physical_null(e,f,b,x,m,fits[b],grid[k]["branches"][b])
                        points[b]=dict(x=x.tolist(),H0=h0,residual_sha256=digest)
                    sim=calibrate(e,fits,"|".join([f,s,a]),generating_means=gen)
                    group.append(dict(m0=m,parameters=points,CLs=sim["CLs"],p_IO=sim["p_IO"],
                                      p_NO=sim["p_NO"],CLs_se=sim["CLs_se"],nulls=sim["nulls"]))
                # The simultaneous one-sided binomial limits use only original draws.
                # The union bound is valid when different masses reuse random numbers.
                limits=[]
                for row in group:
                    null=row["nulls"]["IO"]; count=null["right_counts"][0];n=null["n"]
                    limits.append(float(beta.ppf(1-.05/len(group),count+1,n-count)) if count<n else 1.)
                checks[k]=dict(masses=group,simultaneous_95_upper_on_largest_p_IO=max(limits))
                persist(mass_file.name,checks)
            print("Physical generating masses",f,s,len(checks),flush=True)
    all_scale_factors(observed,grid)
    precision_at_decisions(observed)


if __name__=="__main__":
    run()
