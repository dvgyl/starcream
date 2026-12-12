"""Check integration accuracy, the stored likelihood and the equation-of-state bounds."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import camb
import numpy as np
from models import build,evaluate,shape
from sky import BASE,HERE,MASS,PRIORS,SCALE,configure,lcdm_start,params,predictions,read,residual,save
from tables import band_blocks,fixed_depth,table


def extrema(p,x,family):
    if family=="lambda" or np.all(x[7:]==0):
        return [-1.,-1.]
    if family=="CPL":
        return sorted((x[7]-1,x[8]-1))
    a,_=shape(x[7:],family)
    b=camb.CAMBdata()
    b.calc_background_no_thermo(p)
    a0=np.log(a[:-1])
    step=np.diff(np.log(a))
    frac=np.array([0.,1/3,2/3,1.])
    _,w=b.get_dark_energy_rho_w(np.exp(a0[:,None]+step[:,None]*frac).ravel())
    row=w.reshape(-1,4)
    coeff=row@np.linalg.inv(np.vander(frac,4)).T
    lo,hi=float(w.min()),float(w.max())
    for c in coeff:
        for rt in np.roots(np.polyder(c)):
            if abs(rt.imag)<1.e-11 and 0<rt.real<1:
                v=float(np.polyval(c,rt.real))
                lo,hi=min(lo,v),max(hi,v)
    return [lo,hi]


def check(job):
    family,branch,k,item=job
    x=np.array(item["x"])
    p=build(x,family,branch)
    bounds=extrema(p,x,family)
    configure(p,boost=1.45)
    try:
        b=camb.get_results(p)
        inp,aux=predictions(b)
    except (ValueError,camb.CAMBError) as exc:
        return dict(family=family,branch=branch,k=k,source=item["file"],index=item["index"],
                    baseline=item["chi2"],change=None,error=str(exc),interpolant_w_range=bounds)
    r=residual(inp,x[6])
    tau=BASE[5]+SCALE[5]*x[5]
    penalty=0. if k is None else ((tau-PRIORS[k][0])/PRIORS[k][1])**2
    chi=float(r@r+penalty)
    return dict(family=family,branch=branch,k=k,source=item["file"],index=item["index"],
                baseline=item["chi2"],boosted=chi,change=chi-item["chi2"],fstar=aux["fstar"],
                interpolant_w_range=bounds)


def run(at_depth=False):
    if at_depth:
        checks={"NO":(.06,.065,.0655,.067,.09,.092,.094),"IO":(.06,.084,.086,.098,.101)}
        atlas=fixed_depth()
        pairs={(b,t) for b,ts in checks.items() for t in ts}
        pairs.update(("zero",t) for ts in checks.values() for t in ts)
        jobs=[]
        for b,t in sorted(pairs):
            data=atlas.get(f"{t:.7f}",{}).get(b)
            if data:
                row=read(HERE/data["file"])[data["index"]]
                jobs.append((data["family"],b,None,{**row,**data}))
        name="threshold_accuracy.json"
    else:
        t=table()
        jobs=[(row["family"],branch,k,row) for fam,group in t.items() for branch,items in group.items()
              for k,row in enumerate(items)]
        name="accuracy_checks.json"
    out=[]
    previous=read(HERE/name) if (HERE/name).exists() else []
    def key(job):
        fam,br,k,item=job
        return (fam,br,k,item["file"],item["chi2"])
    by_id={(row["family"],row["branch"],row["k"],row["source"],row["baseline"]):row
           for row in previous}
    for job in jobs:
        if key(job) in by_id:
            row=dict(by_id[key(job)],index=job[-1]["index"],tau=job[-1]["tau"])
            out.append(row)
    jobs=[job for job in jobs if key(job) not in by_id]
    with ProcessPoolExecutor(3) as pool:
        for job,row in zip(jobs,pool.map(check,jobs)):
            out.append(dict(row,tau=job[-1]["tau"]))
            save(name,out)
            print(row["family"],row["branch"],row["k"],row["change"],flush=True)
    save(name,out)


def reference():
    from spectra_profile import residual as archived
    x=lcdm_start("NO")
    p=params(x[:6],MASS["NO"])
    configure(p)
    b=camb.get_results(p)
    inp,aux=predictions(b)
    diff=float(np.max(abs(residual(inp,x[6])-archived(x,MASS["NO"]))))
    if diff>3.e-9:
        raise ValueError("The likelihood differs from the calibrated implementation.")
    out=band_blocks(inp[2],inp[3],1+.0025*x[6])
    out.update(max_residual_difference=diff,**aux)
    save("reference_checks.json",out)
    print(diff,out,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("job",choices=("reference","accuracy","depth"))
    args=parser.parse_args()
    if args.job=="reference":
        reference()
    else:
        run(at_depth=args.job=="depth")

