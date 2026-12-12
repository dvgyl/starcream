"""Test the dependence of the early CAMB rulers on the scalar history."""
import json
from pathlib import Path
import camb
import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit
from calibrate import BC, ROWS, Z, Y, white
from verify import C3, EARLY

ROOT=Path(__file__).resolve().parent
CHOLESKY=np.linalg.cholesky(np.array(C3,float))
MU=np.array(EARLY,float)


def evaluate(x,mass,field=True,n=850,boost=1.0,count=3):
    ob,oc,h0,g,zt,log_on = x
    ob*=.001
    oc*=.01
    p=camb.CAMBparams()
    p.set_cosmology(H0=h0,ombh2=ob,omch2=oc,mnu=mass,num_massive_neutrinos=count,nnu=3.044)
    p.set_accuracy(AccuracyBoost=boost)
    if field:
        a=np.geomspace(1.e-7,1,n)
        u=-np.log(a)
        # The early pulse approaches w=-1 at both ends. The high plateau has w<1.
        early=expit(15*(u-log_on))*expit(15*(np.log(1701)-u))
        late=expit(35*(np.log1p(zt)-u))
        w=-1+1.e-8+(2-3.e-8)*early+(g/3)*(1-early)*late
        p.set_dark_energy_w_a(a,w,dark_energy_model="fluid")
    b=camb.get_background(p)
    d=b.get_derived_params()
    m=b.comoving_radial_distance(Z)/d["rdrag"]
    h=299792.458/b.hubble_parameter(Z)/d["rdrag"]
    v=np.cbrt(Z*m*m*h)
    pred=[dict(DM_over_rs=m[i],DH_over_rs=h[i],DV_over_rs=v[i])[r[2]] for i,r in enumerate(ROWS)]
    r=np.r_[white(BC,pred-Y),white(CHOLESKY,np.array([.01*d["thetastar"],ob,oc])-MU)]
    return r,dict(chi2=float(r@r),bao=float(r[:13]@r[:13]),early=float(r[13:]@r[13:]),
                  rdrag=d["rdrag"],rstar=d["rstar"],zstar=d["zstar"],H0=h0,
                  chi2_without_DV=float(r[1:]@r[1:]),
                  scalar_fraction_zstar=float(b.get_Omega("de",d["zstar"])),
                  params=[float(v) for v in x],scalar=field,samples=n,accuracy_boost=boost)


def main():
    out={}
    for mass in (.060,.100):
        base=np.array([22.23,11.92,67.4,1.0,.25,np.log(61)])
        matched=[evaluate(base,mass,field=f)[1] for f in (False,True)]
        def residual(t):
            return evaluate(t,mass)[0]
        def jac(t):
            d=np.array([.002,.002,.015,.002,.0005,.00025])
            return np.stack([(residual(t+v)-residual(t-v))/(2*step) for v,step in zip(np.diag(d),d)],axis=1)
        candidates=[]
        for z_on in (42,75):
            x=base.copy()
            x[-1]=np.log1p(z_on)
            fit=least_squares(residual,x,jac=jac,bounds=([20,10,50,0,.05,np.log(19)],[25,14,90,5.8,1,np.log(601)]),
                              max_nfev=65,ftol=3e-7,xtol=3e-6)
            candidates.append(evaluate(fit.x,mass,n=1700,boost=1.5)[1])
        out[str(mass)]=dict(matched=matched,refined_candidates=candidates)
        print(mass,matched,[r["chi2"] for r in candidates],flush=True)
        (ROOT/"early_history.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    main()
