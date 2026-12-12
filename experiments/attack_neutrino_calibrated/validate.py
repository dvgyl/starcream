"""Test the response with CAMB spectra outside the training set."""
import argparse
import json

import numpy as np

from batchfit import Experiment
from calibration import calibrate, persist
from charts import choose
from observations import HERE, NAMES, select
from physics import BASE, FAMILIES, SCALE, box, center, save_json
from response import LENS, PRIORS, key, load_sample, mass_offset, solve_obs
from sample import record


def raw_cost(r,x,sn,reg):
    v=select(r,sn)
    chi=float(v@v)
    if reg in PRIORS:
        mu,sd=PRIORS[reg]
        chi+=((BASE[5]+SCALE[5]*x[5]-mu)/sd)**2
    return chi


def live_fit(fam,sn,al,reg,b,prof,ch,polish):
    anchor,J,offsets=ch
    row=prof[b]
    lo,hi=box(fam)
    x=np.clip(row["x"],lo,hi)
    m=row["m0"]
    r,meta,path=record(x,fam,b,m)
    best=raw_cost(r,x,sn,reg)
    norm=float(np.linalg.norm(select(r-mass_offset(offsets[b],b,m)-J@(x-anchor),sn)))
    first=best
    trace=[best]
    pred=row["chi2"]
    for it in range(polish):
        current=mass_offset(offsets[b],b,m)
        # Translate the nonlinear mass curve to the observed live sky at the current point.
        moved={z: arr-current+r for z,arr in offsets.items()}
        target=solve_obs(fam,sn,al,reg,(x,J,moved))[b]
        if best-target["chi2"]<.005:
            break
        good=False
        for frac in (1.,.35):
            trial=np.clip(x+frac*(np.array(target["x"])-x),lo,hi)
            tm=m+frac*(target["m0"]-m)
            rr,aa,pp=record(trial,fam,b,tm)
            val=raw_cost(rr,trial,sn,reg)
            if val < best-1.e-5:
                dx=trial-x
                dm=mass_offset(offsets[b],b,tm)-current
                if dx@dx>1.e-10:
                    J=J+np.outer(rr-r-dm-J@dx,dx)/(dx@dx)
                best,r,x,m,meta,path=val,rr,trial,tm,aa,pp
                trace.append(val)
                good=True
                break
        if not good:
            break
    return dict(response_chi2=pred,direct_at_response=first,whitened_error=norm,chi2=best,
                m0=m,x=x.tolist(),tau=meta["tau"],Alens=meta["Alens"],H0=meta["H0"],
                sample=path.name,trace=trace)


def controls():
    checks={}
    x=center("LCDM")
    for b in ("NO","IO"):
        for m in (0., .018, .075):
            r,meta,_=record(x,"LCDM",b,m,tests=True)
            v,alt,_=record(x,"LCDM",b,m,degenerate=True)
            physical=np.array(meta["masses_eV"])
            recovered=np.array(meta["recovered_massive_eV"])
            err=float(np.max(abs(physical[physical>0]-recovered)))
            eq=alt["recovered_massive_eV"]
            if len(eq)!=1 or abs(eq[0]-physical.sum()/3)>3.e-8:
                raise ArithmeticError("Equal-mass control has an incorrect mass sum.")
            if err>3.e-8 or abs(meta["N_eff"]-3.044)>1.e-10:
                raise ArithmeticError("CAMB mass or radiation mismatch.")
            checks[f"{b}_{m}"]=dict(max_internal_eV_error=err,physical=meta,degenerate=alt,
                whitened_difference={s:float(np.linalg.norm(select(r-v,s))) for s in NAMES},
                delta_chi2_degenerate_minus_exact={s:float(select(v,s)@select(v,s)-select(r,s)@select(r,s)) for s in NAMES})
    y=x.copy()
    y[7]=1.35
    a,_,_=record(x,"LCDM","IO")
    b,_,_=record(y,"LCDM","IO")
    checks["lensing_split"]=dict(max_reconstruction_change=float(np.max(abs((a-b)[13:32]))),
                                  max_bao_change=float(np.max(abs((a-b)[:13]))),
                                  high_ell_norm=float(np.linalg.norm((a-b)[32:645])))
    save_json("physical_checks.json",checks)
    return checks


def run():
    if not (HERE/"physical_checks.json").exists():
        controls()
    prof=json.loads((HERE/"summary.json").read_text())["profiles"]
    mc=json.loads((HERE/"mc_calibration.json").read_text())["regimes"]
    path=HERE/"live_profiles.json"
    output=json.loads(path.read_text()) if path.exists() else {}
    # Check both lensing settings and every catalog. Include the observed decision
    # boundary when present and one higher-depth point when it is absent.
    for f in FAMILIES:
        for s in NAMES:
            for al in LENS:
                fixed={k.rsplit("|",1)[-1]:v for k,v in mc.items() if k.startswith("|".join([f,s,al,""])) and
                       k.rsplit("|",1)[-1][0].isdigit()}
                nearest=min(fixed,key=lambda n:abs(np.log(max(fixed[n]["CLs"],1.e-15)/.05)))
                regs=["free","prior054",nearest]
                for reg in dict.fromkeys(regs):
                    k=key(f,s,al,reg)
                    if k in output:
                        continue
                    ch,_=choose(f,s,al,reg)
                    iterations=3 if (s=="Dovekie" and reg=="prior054") else 1
                    rows={b:live_fit(f,s,al,reg,b,prof[k]["branches"],ch,iterations) for b in ("NO","IO")}
                    q=rows["IO"]["chi2"]-rows["NO"]["chi2"]
                    ref,J,raw=ch
                    corrected=dict(raw)
                    for b,row in rows.items():
                        delta=load_sample(row["sample"])[0]-mass_offset(raw[b],b,row["m0"])-J@(np.array(row["x"])-ref)
                        corrected[b]=raw[b]+delta
                    experiment=Experiment(f,s,al,reg,ch)
                    means={b:experiment.physical_mean(load_sample(v["sample"])[0],v["tau"]) for b,v in rows.items()}
                    live_null=calibrate(experiment,prof[k]["branches"],"|".join([f,s,al]),generating_means=means)
                    second=(ref,J,corrected)
                    p2=solve_obs(f,s,al,reg,second)
                    sim=calibrate(Experiment(f,s,al,reg,second),p2,"|".join([f,s,al]))
                    output[k]=dict(branches=rows,direct_q=q,response_q=mc[k]["q"][0],physical_null=live_null,
                                   recentered={n:sim[n] for n in ("p_IO","CLs","CLs_se","sigma_IO","q")},
                                   direct_minus_response_q=q-mc[k]["q"][0])
                    persist("live_profiles.json",output)
                print("live",f,s,al,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--controls",action="store_true")
    args=parser.parse_args()
    if args.controls:
        controls()
    else:
        run()

