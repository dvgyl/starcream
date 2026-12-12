"""Check the branch fits with independent starting histories and active coordinates."""
import argparse
import camb
import numpy as np
from models import COARSE,FINE,domain,evaluate,initial
from profiles import fit,score
from sky import BASE,HERE,PRIORS,SCALE,read,save


def known(family,branch):
    rows=[]
    for prefix in ("profiles","escape","refine"):
        p=HERE/f"{prefix}_{family}_{branch}.json"
        if p.exists():
            rows.extend(read(p))
    return rows


def refine(family,branch):
    name=f"refine_{family}_{branch}.json"
    archive=read(HERE/name) if (HERE/name).exists() else []
    rows=known(family,branch)
    j0=np.load(HERE/f"response_{family}.npz")["j"]
    n=j0.shape[1]
    # The initial searches support a low-redshift roll and a high-redshift pulse.
    # Also test a late roll in the next redshift interval and a distinct early cutoff.
    saved_j=np.load(HERE/f"profiles_{family}_{branch}.npz")["j"]
    for k,prior in enumerate(PRIORS):
        if any(row["prior"]==list(prior) for row in archive):
            continue
        def cost(row):
            return row["data_chi2"]+((row["tau"]-prior[0])/prior[1])**2
        start=min(rows+archive,key=cost)
        x=np.array(start["x"])
        fixed={i:0. for i in range(7,n) if x[i]<1.e-6 and i not in (7,8,n-3,n-1)}
        j=saved_j.copy()
        # Separate the high-redshift derivative from the boundary secant.
        r,_=evaluate(x,family,branch)
        for i in [7,8,n-3,n-1]:
            if i in fixed:
                continue
            v=x.copy()
            dv=.015 if i==n-1 else (.03 if i==n-3 else .055)
            v[i]+=dv if x[i]+dv<domain(family)[1][i] else -dv
            try:
                rr,_=evaluate(v,family,branch)
                j[:,i]=(rr-r)/(v[i]-x[i])
            except (camb.CAMBError, ValueError):
                j[:,i]=j0[:,i]
        row,j=fit(family,branch,x,j,prior,fixed=fixed,maxiter=12)
        row["start_kind"]="active coordinates from direct prior and fixed-depth searches"
        if cost(row)>cost(start)+1.e-8:
            raise ValueError("The refinement increased the score.")
        archive.append(row)
        save(name,archive)


def alternate(branch):
    family="fine"
    rows=known(family,branch)
    j=np.load(HERE/"response_fine.npz")["j"]
    ref=min(rows,key=lambda r:r["data_chi2"]+((r["tau"]-.054)/.007)**2)
    dest=HERE/f"alternate_{branch}.json"
    out=read(dest) if dest.exists() else []
    for tag,late,early in [
        ("freezing",[0,.2,.2,.15,.1,.05,.02],[0,.2,0]),
        ("kination-switch",[1.5,.03,0,0,.12,0,0],[0,0,.04]),
        ("late-constant",[.20,.20,.20,.20,.20,.20,.20],[0,0,0])]:
        if any(r["start_kind"]==tag for r in out):
            continue
        x=np.array(ref["x"])
        x[7:]=0
        x[7:7+len(late)]=late
        x[-3:]=early
        for factor in (1.,.65,.35,.15):
            trial=x.copy()
            trial[7:]*=factor
            try:
                row,_=fit(family,branch,trial,j,PRIORS[0],maxiter=10)
                row["initial_shape_factor"]=factor
                break
            except (ValueError,camb.CAMBError):
                continue
        else:
            raise RuntimeError("Could not initialize the alternate scalar history.")
        row["start_kind"]=tag
        out.append(row)
        save(f"alternate_{branch}.json",out)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("family")
    p.add_argument("branch")
    p.add_argument("--alternate",action="store_true")
    args=p.parse_args()
    if args.alternate:
        alternate(args.branch)
    else:
        refine(args.family,args.branch)

