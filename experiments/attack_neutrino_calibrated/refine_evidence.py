"""Integrate narrow nuisance regions using two orders and independent scrambles."""
import copy
import json

import numpy as np

from batchfit import Experiment
from calibration import persist, stable_seed
from charts import choose
from evidence import bayes
from null_checks import all_scale_chart, future_threshold_precision
from observations import HERE


def precise(e,label,log_ratio_shift=0.):
    # The first and second integrations approach the truncated normal in opposite
    # coordinate orders. Each uses an exact change of variables near both bounds.
    for power in range(9,14):
        main=bayes(e,stable_seed(label+"|reverse"),power,tail_power=4,reverse_de=True)
        second=bayes(e,stable_seed(label+"|forward"),power,tail_power=4)
        delta=max(abs(np.log(main[p]/second[p])) for p in ("uniform","log"))
        error=max(v[key] for v in (main,second) for key in ("se_log_uniform","se_log_log"))
        if max(delta,error)<.008:break
    factor=float(np.exp(log_ratio_shift))
    for odds in (main,second):
        for prior in ("uniform","log"):odds[prior]*=factor
    return dict(result=main,other_order=second,max_abs_change_logB=float(delta),
                maximum_scramble_se=float(error),target_met=bool(max(delta,error)<.008))


def translated(e,fit,physical):
    # Branch-specific offsets outside the original column space are constant
    # across that branch. Their exact likelihood ratio multiplies both mass integrals.
    moved=copy.copy(e);moved.loc=dict(e.loc);constant={}
    for b in ("NO","IO"):
        v=physical["branches"][b];mu=np.array(v["projected_mean"])
        moved.loc[b]=e.loc[b]+mu-e.mean(b,fit[b])
        d=mu-e.obs
        constant[b]=v["direct_chi2"]-d@d
    return moved,float(-.5*(constant["NO"]-constant["IO"]))


def run():
    summary=json.loads((HERE/"summary.json").read_text());prof=summary["profiles"]
    grid=json.loads((HERE/"physical_grid.json").read_text())
    future=json.loads((HERE/"all_scale_factors_CPL.json").read_text())
    future_threshold_precision(future)
    persist("all_scale_factors_CPL.json",future)
    path=HERE/"evidence_precision.json"
    checks=json.loads(path.read_text()) if path.exists() else {"main":{},"all_scale_factors":{}}
    for k,profile in prof.items():
        f,s,a,t=k.split("|")
        if f not in ("canonical","nonphantom"):continue
        if k not in checks["main"]:
            ch,_=choose(f,s,a,t);e=Experiment(f,s,a,t,ch)
            shifted,logc=translated(e,profile["branches"],grid[k])
            primary=precise(e,k+"|evidence")
            recentered=precise(shifted,k+"|recentered-evidence",logc)
            seed=stable_seed("|".join([f,s,a,"evidence"]))
            pilot=bayes(shifted,seed)
            pilot_error=max(abs(np.log(pilot[p]*np.exp(logc)/grid[k]["recentered_odds"][p])) for p in ("uniform","log"))
            if pilot_error>1.e-5:raise ArithmeticError(f"The translated evidence disagrees with the original-basis check in {k}.")
            checks["main"][k]=dict(pilot=profile["odds"],primary=primary,recentered=recentered,
                                    translated_basis_check=float(pilot_error))
            if len(checks["main"])%24==0:persist(path.name,checks)
        v=checks["main"][k]
        profile["odds"]=v["primary"]["result"];grid[k]["recentered_odds"]=v["recentered"]["result"]
    for k,case in future.items():
        if k not in checks["all_scale_factors"]:
            f,s,a,t=k.split("|");ch,_=choose(f,s,a,t)
            e=Experiment(f,s,a,t,all_scale_chart(ch))
            checks["all_scale_factors"][k]=precise(e,k+"|future-evidence")
            if len(checks["all_scale_factors"])%24==0:persist(path.name,checks)
        case["odds"]=checks["all_scale_factors"][k]["result"]
    persist(path.name,checks)
    persist("summary.json",summary);persist("physical_grid.json",grid);persist("all_scale_factors_CPL.json",future)
    print("Independent evidence integrations",len(checks["main"]),len(checks["all_scale_factors"]),flush=True)


if __name__=="__main__":
    run()
