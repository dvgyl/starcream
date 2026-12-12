"""Check CPL histories that cross from higher early w to lower late w."""
import argparse
import camb
import numpy as np
from models import evaluate,initial
from profiles import fit
from sky import HERE,MASS,PRIORS,read,save


def run(branch):
    dest=HERE/f"cross_cpl_{branch}.json"
    out=read(dest) if dest.exists() else []
    j=np.load(HERE/"response_CPL.npz")["j"]
    for w0,early in ((-2.6,.03),(-1.45,-.35)):
        if any(row.get("starting_w")==[w0,early] for row in out):
            continue
        x=initial("CPL",branch)
        x[7:]=[1+w0,1+early]
        r,aux=evaluate(x,"CPL",branch)
        j_local=j.copy()
        for i in (2,7,8):
            v=x.copy()
            v[i]+=.04 if i==2 else .012
            try:
                s,_=evaluate(v,"CPL",branch)
                j_local[:,i]=(s-r)/(v[i]-x[i])
            except (camb.CAMBError,ValueError):
                pass
        row,_=fit("CPL",branch,x,j_local,PRIORS[0],maxiter=10)
        row.update(starting_w=[w0,early],start_fstar=aux["fstar"],start_data_chi2=float(r@r))
        out.append(row)
        save(dest.name,out)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("branch",choices=MASS)
    run(parser.parse_args().branch)
