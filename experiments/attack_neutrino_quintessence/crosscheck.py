"""Recheck accepted optical-depth intervals with interpolated parameter vectors."""
import argparse
import camb
import numpy as np
from models import evaluate
from profiles import fit
from sky import BASE,HERE,MASS,SCALE,parts,read,save
from tables import pool


def run(branch,depths):
    dest=HERE/f"cross_depth_{branch}.json"
    out=read(dest) if dest.exists() else []
    for tau in depths:
        if any(abs(r["tau"]-tau)<1.e-9 for r in out):
            continue
        rows=pool(branch)
        candidates=[]
        for family in ("canonical","fine","regular","turn"):
            available=[r for r in rows if r["family"]==family]
            left=[r for r in available if .0001<tau-r["tau"]<=.028]
            right=[r for r in available if .0001<r["tau"]-tau<=.028]
            if not left or not right:
                continue
            choices=[]
            for a in left:
                for b in right:
                    h=(tau-a["tau"])/(b["tau"]-a["tau"])
                    chord=(1-h)*a["data_chi2"]+h*b["data_chi2"]
                    # Subtract the chord error expected for the common optical-depth curvature.
                    rank=chord-5200*(tau-a["tau"])*(b["tau"]-tau)
                    choices.append((rank,h,a,b))
            rank,h,a,b=min(choices,key=lambda z:z[0])
            x=(1-h)*np.array(a["x"])+h*np.array(b["x"])
            x[5]=(tau-BASE[5])/SCALE[5]
            candidates.append((rank,family,x))
        if not candidates:
            raise ValueError("No pair of histories brackets this optical depth.")
        tested=[]
        for _,family,x in sorted(candidates,key=lambda z:z[0])[:3]:
            try:
                r,aux=evaluate(x,family,branch)
                tested.append((float(r@r),family,x))
            except (camb.CAMBError,ValueError):
                continue
        if not tested:
            raise ValueError("No finite interpolated history.")
        _,family,x=min(tested,key=lambda z:z[0])
        jpath=HERE/(f"{family}_j_{branch}.npz" if family in ("turn","regular") else f"profiles_{family}_{branch}.npz")
        j=np.load(jpath)["j"]
        held={i:0. for i in range(7,len(x)) if x[i]<1.e-9}
        held[5]=x[5]
        row,_=fit(family,branch,x,j,fixed=held,maxiter=7)
        row["trial_chi2"]=[dict(family=f,chi2=q) for q,f,_ in tested]
        out.append(row)
        save(dest.name,sorted(out,key=lambda q:q["tau"]))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("branch",choices=MASS)
    p.add_argument("tau",nargs="+",type=float)
    args=p.parse_args()
    run(args.branch,args.tau)

