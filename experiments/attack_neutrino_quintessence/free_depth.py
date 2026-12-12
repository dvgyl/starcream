"""Compare the two optical-depth reference choices with direct spectra."""
import argparse
import camb
import numpy as np
from models import domain,evaluate
from profiles import fit
from sky import HERE,MASS,PRIORS,read,save
from tables import families,pool


def improve(branch,prior):
    name=f"cross_free_{branch}.json"
    done=read(HERE/name) if (HERE/name).exists() else []
    prior_key=list(prior) if prior is not None else None
    available=[r for r in pool(branch) if r["family"] in families("canonical")]
    def cost(r):
        penalty=((r["tau"]-prior[0])/prior[1])**2 if prior else 0.
        return r["data_chi2"]+penalty
    start=min(available,key=cost)
    previous=[r for r in done if r["prior"]==prior_key]
    if previous and cost(start)>=min(cost(r) for r in previous)-.003:
        return
    family=start["family"]
    x=np.array(start["x"])
    source=(f"{family}_j_{branch}.npz" if family in ("regular","turn")
            else f"profiles_{family}_{branch}.npz")
    j=np.load(HERE/source)["j"]
    r,_=evaluate(x,family,branch)
    held={i:0. for i in range(7,len(x)) if x[i]<1.e-7}
    low,high=domain(family)
    # Refresh the local response at the best sampled point. The calibration
    # derivative uses only the measured residual, so it needs no CAMB run.
    from sky import P,white
    cal=1+.0025*x[6]
    j[:,6]=0
    j[32:645,6]=-.005/cal*(r[32:645]+white(P["chol"],P["data"]))
    j[645:647,6]=-.005/cal*(r[645:647]+P["low_data"]/P["low_err"])
    j[647,6]=1.
    for i in range(len(x)):
        if i==6 or i in held:
            continue
        step=.11 if i<7 else max(.002,min(.04,x[i]*.15))
        v=x.copy()
        v[i]+=step if x[i]+step<high[i] else -step
        try:
            q,_=evaluate(v,family,branch)
            j[:,i]=(q-r)/(v[i]-x[i])
        except (camb.CAMBError,ValueError):
            continue
    row,_=fit(family,branch,x,j,prior=prior,fixed=held,maxiter=12)
    row["initial_file"]=start["file"]
    row["initial_score"]=cost(start)
    done.append(row)
    save(name,done)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("branch",choices=MASS)
    args=parser.parse_args()
    improve(args.branch,None)
    improve(args.branch,PRIORS[2])
