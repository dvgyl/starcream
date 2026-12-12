"""Check sensitivity to the near-vacuum part of the stored scalar history."""
import argparse
import camb
import numpy as np
from sky import BASE,P,PRIORS,SCALE,configure,lcdm_start,original_history,params,parts,predictions,residual,save


def run(floor):
    coords,a,w=original_history("pulse")
    x=lcdm_start("NO")
    x[:3]=(np.array(coords)-BASE[:3])/SCALE[:3]
    p=params(x[:6],.060)
    q=w+1
    q=q+(floor-1.e-8)*(1-q/2)
    p.set_dark_energy_w_a(a,q-1,"fluid")
    configure(p)
    b=camb.get_results(p)
    inp,aux=predictions(b)
    r=residual(inp,x[6])
    tau=(BASE+SCALE*x[:6])[5]
    out=dict(floor=floor,**aux,first_low_TT=float(inp[3][0]),parts=parts(r),
             chi2=float(r@r+((tau-PRIORS[0][0])/PRIORS[0][1])**2))
    save(f"pulse_floor_{floor:g}.json",out)
    print(out)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("floor",type=float)
    run(parser.parse_args().floor)

