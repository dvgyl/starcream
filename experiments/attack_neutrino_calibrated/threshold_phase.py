"""Resolve the low-depth transition using common, high-statistics Gaussian draws."""
import json

import numpy as np

from batchfit import Experiment
from calibration import calibrate, persist
from charts import choose
from null_checks import all_scale_chart
from observations import HERE, NAMES
from physical_grid import physical, recentered_chart
from physics import box
from response import solve_obs


def intervals(rows,method):
    values=sorted((float(t),r[method]) for t,r in rows.items())
    brackets=[]
    def side(v):
        if v["CLs"]+1.96*v["CLs_se"]<.05:return -1
        if v["CLs"]-1.96*v["CLs_se"]>.05:return 1
        return 0
    for (t,v),(u,w) in zip(values,values[1:]):
        if (v["CLs"]<.05)==(w["CLs"]<.05):continue
        sign=-1 if v["CLs"]<.05 else 1
        left=[x for x,p in values if x<=t and side(p)==sign]
        right=[x for x,p in values if x>=u and side(p)==-sign]
        brackets.append(dict(lower=t,upper=u,mc_lower=max(left) if left else None,mc_upper=min(right) if right else None))
    return brackets


def run():
    path=HERE/"threshold_phase.json"
    result=json.loads(path.read_text()) if path.exists() else {}
    for tag in ("LCDM","canonical","nonphantom","nonphantom_all_a"):
        future=tag=="nonphantom_all_a"
        f="nonphantom" if future else tag
        for sn in NAMES:
            label="|".join([tag,sn,"fixed"])
            group=result.setdefault(label,{"points":{}})
            if "intervals" in group:continue
            points=group["points"]
            def add(t):
                reg=f"{t:.7f}"
                if reg in points:return points[reg]
                original,_=choose(f,sn,"fixed",reg)
                ch=all_scale_chart(original) if future else original
                fit=solve_obs(f,sn,"fixed",reg,ch,open_cpl_endpoints=future)
                r={};params={}
                for b,row in fit.items():
                    x=np.array(row["x"])
                    if future:x[8]+=x[9]
                    x=np.clip(x,*box(f,open_cpl_endpoints=future))
                    r[b],meta,digest=physical(x,f,b,row["m0"])
                    params[b]=dict(x=x.tolist(),m0=row["m0"],H0=meta["H0"],residual_sha256=digest)
                moved=recentered_chart(ch,r,fit)
                entry={"branches":params}
                for method,chart,rows in [("primary",ch,fit),("recentered",moved,solve_obs(f,sn,"fixed",reg,moved,open_cpl_endpoints=future))]:
                    e=Experiment(f,sn,"fixed",reg,chart,open_cpl_endpoints=future)
                    means={b:e.physical_mean(r[b],t) for b in ("NO","IO")}
                    entry[method]=calibrate(e,rows,label+"|paired-phase",n=10000,generating_means=means,
                                             mixture_size=40000,force_mixture=True)
                points[reg]=entry
                persist(path.name,result)
                return entry
            coarse=[.04,.045,.05,.055,.060]
            for t in coarse:add(t)
            low=add(.04)
            if any(abs(low[m]["CLs"]-.05)<3*low[m]["CLs_se"] for m in ("primary","recentered")):
                for t in (.04125,.0425,.04375):add(t)
            for _ in range(4):
                edges=set()
                for method in ("primary","recentered"):
                    edges.update((r["lower"],r["upper"]) for r in intervals(points,method)
                                 if r["upper"]-r["lower"]>.000313)
                if not edges:break
                for left,right in sorted(edges):add(round((left+right)/2,7))
            group["intervals"]={m:intervals(points,m) for m in ("primary","recentered")}
            persist(path.name,result)
            print("High-statistics depth scan",tag,sn,len(points),flush=True)
    return result


if __name__=="__main__":
    run()
