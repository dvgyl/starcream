"""Test the information lost at fixed primary compression coordinates."""
import json
import camb
import numpy as np
from scipy.optimize import brentq
from calibrate import ROOT,BASE,SCALE,params,geometry
from spectra_profile import residual


def main():
    best=json.loads((ROOT/"spectra_0.000.json").read_text())[0]
    base=(np.array(best["pars"])-BASE)/SCALE
    def theta(t,m):
        return .01*camb.get_background(params(t,m)).get_derived_params()["thetastar"]
    target=theta(base,0.)
    out=[]
    for mass in (0.,.059,.100):
        t=base.copy()
        def delta(h):
            t[2]=(h-BASE[2])/SCALE[2]
            return theta(t,mass)-target
        h=brentq(delta,58.,78.,xtol=1e-8)
        t[2]=(h-BASE[2])/SCALE[2]
        r=residual(np.r_[t,(best["cal"]-1)/.0025],mass)
        cg=geometry(t,mass,"base_Alens")[13:]
        record=dict(mass=mass,H0=h,theta=theta(t,mass),five_chi2=float(cg@cg),
                    high_primary=float(r[32:-3]@r[32:-3]),lowTT=float(r[-3:-1]@r[-3:-1]),
                    reconstruction=float(r[13:32]@r[13:32]),bao=float(r[:13]@r[:13]))
        out.append(record)
    (ROOT/"matched_primary.json").write_text(json.dumps(out,indent=2)+"\n")
    print(out)


if __name__=="__main__":
    main()
