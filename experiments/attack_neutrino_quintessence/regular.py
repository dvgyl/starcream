"""Search near the fits with a positive floor on the total enthalpy."""
import argparse
import numpy as np
from models import evaluate, initial
from profiles import fit
from sky import BASE,HERE,PRIORS,SCALE,read,save


def rows_from(pattern):
    return [r for f in HERE.glob(pattern) for r in read(f)]


def solve(branch, depths, family):
    prior_name=f"profiles_{family}_{branch}.json"
    scan_name=f"escape_{family}_{branch}.json"
    priors=rows_from(prior_name)
    scan=rows_from(scan_name)
    seeds=rows_from(f"profiles_fine_{branch}.json")+rows_from(f"refine_fine_{branch}.json")+rows_from(f"escape_fine_{branch}.json")
    j=np.load(HERE/"response_fine.npz")["j"]
    if (HERE/f"{family}_j_{branch}.npz").exists():
        j=np.load(HERE/f"{family}_j_{branch}.npz")["j"]
    for pri,tau in [(pr,None) for pr in PRIORS if list(pr) not in [r["prior"] for r in priors]]+[(None,t) for t in depths if not any(abs(t-r["tau"])<1.e-8 for r in scan)]:
        pool=seeds+priors+scan
        if pri:
            closest=min(pool,key=lambda r:r["data_chi2"]+((r["tau"]-pri[0])/pri[1])**2)
        else:
            closest=min(pool,key=lambda r:abs(r["tau"]-tau))
        x=np.array(closest["x"])
        # Focus on the low-redshift roll and the two early directions that the fits use.
        free_shape=(7,8,len(x)-3,len(x)-1)
        fixed={i:0. for i in range(7,len(x)) if i not in free_shape}
        for i,v in fixed.items():
            x[i]=v
        if tau is not None:
            x[5]=(tau-BASE[5])/SCALE[5]
            fixed[5]=x[5]
        if not priors:
            r,_=evaluate(x,family,branch)
            for i in free_shape:
                d=.015 if i==len(x)-1 else .04
                y=x.copy()
                y[i]+=d if y[i]<1.9 else -d
                s,_=evaluate(y,family,branch)
                j[:,i]=(s-r)/(y[i]-x[i])
        row,j=fit(family,branch,x,j,pri,fixed=fixed,maxiter=12)
        if pri:
            priors.append(row)
            save(prior_name,priors)
        else:
            scan.append(row)
            save(scan_name,sorted(scan,key=lambda r:r["tau"]))
        np.savez_compressed(HERE/f"{family}_j_{branch}.npz",j=j)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("branch")
    p.add_argument("tau",nargs="*",type=float)
    p.add_argument("--family",choices=("regular","turn"),default="regular")
    args=p.parse_args()
    solve(args.branch,args.tau,args.family)

