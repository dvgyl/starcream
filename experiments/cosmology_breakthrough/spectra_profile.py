"""Compare the parameter compression with direct primary CMB bandpowers."""
import argparse
import json
import numpy as np
import camb
from calibrate import ROOT, BASE, SCALE, PRIORS, ROWS, BC, Y, Z, LC, LENS, params, white

P=dict(np.load(ROOT/"plik.npz"))


def primary_theory(dl):
    w=P["win"]
    return np.r_[w@dl[:2509,0],w[:199]@dl[:2509,3],w[:199]@dl[:2509,1]]


def residual(x, mass, accuracy=4):
    t=x[:6]
    cal=1+.0025*x[6]
    p=params(t,mass)
    p.set_for_lmax(4000,lens_output_margin=1250,lens_potential_accuracy=accuracy,nonlinear=True)
    p.NonLinearModel.set_params(halofit_version="mead2016")
    b=camb.get_results(p)
    dl=b.get_lensed_scalar_cls(lmax=3001,CMB_unit="muK")
    kk=b.get_lens_potential_cls(lmax=3001)[:,0]*np.pi/2
    d=b.get_derived_params()
    h=299792.458/(d["rdrag"]*b.hubble_parameter(Z))
    m=b.comoving_radial_distance(Z)/d["rdrag"]
    v=np.cbrt(Z*m*m*h)
    bao=np.array([dict(DH_over_rs=h[i],DM_over_rs=m[i],DV_over_rs=v[i])[r[2]] for i,r in enumerate(ROWS)])
    spec=np.array([dl[:,0],dl[:,3],dl[:,1],dl[:,2],kk])
    lens=np.einsum("bsl,sl->b",LENS["response"],spec)-LENS["offset"]
    return np.r_[white(BC,bao-Y),white(LC,lens-LENS["data"]),
                 white(P["chol"],primary_theory(dl)/cal**2-P["data"]),
                 (P["low_win"]@dl[:2509,0]/cal**2-P["low_data"])/P["low_err"],x[6]]


def derivatives(x,mass,acc=1):
    j=[]
    for e in .25*np.eye(7):
        j.append((residual(x+e,mass,acc)-residual(x-e,mass,acc))/.5)
    return np.array(j).T


def run(mass,tag=None):
    tag=tag if tag is not None else f"{mass:.3f}"
    out=[]
    j0=np.load(ROOT/"spectra_jacobian.npy")
    last_x=np.zeros(7)
    last_r=residual(last_x,mass)
    for mu,sd in PRIORS:
        x,j,r=last_x.copy(),j0.copy(),last_r.copy()
        prior_grad=np.zeros(7)
        prior_grad[5]=SCALE[5]/sd
        def aug(res,t):
            return np.r_[res,((BASE+SCALE*t[:6])[5]-mu)/sd]
        rebuilds=0
        for iteration in range(18):
            y=aug(r,x)
            step=np.linalg.lstsq(np.vstack([j,prior_grad]),-y,rcond=None)[0]
            if np.linalg.norm(step)<.012:
                break
            accepted=False
            for ratio in (1.,.4,.12):
                dx=step*ratio
                prop=residual(x+dx,mass)
                yy=aug(prop,x+dx)
                if yy@yy<y@y:
                    j+=np.outer(prop-r-j@dx,dx)/(dx@dx)
                    x,r=x+dx,prop
                    accepted=True
                    break
            if not accepted:
                if rebuilds or np.linalg.norm(step)<.025:
                    break
                j=derivatives(x,mass,4)
                rebuilds+=1
        y=aug(r,x)
        parts=[float(q@q) for q in (r[:13],r[13:32],r[32:-3],r[-3:-1],r[-1:],y[-1:])]
        out.append(dict(mass=mass,prior=[mu,sd],pars=(BASE+SCALE*x[:6]).tolist(),cal=1+.0025*x[6],
                        chi2=float(y@y),parts=parts,iterations=iteration+1,
                        step_norm=float(np.linalg.norm(step)),fresh_jacobians=rebuilds))
        print("spectra",mass,mu,out[-1]["chi2"],flush=True)
        last_x,last_r=x,r
        (ROOT/f"spectra_{tag}.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("stage",choices=("jacobian","mass","test"))
    parser.add_argument("--mass",type=float,default=.059)
    a=parser.parse_args()
    if a.stage=="jacobian":
        np.save(ROOT/"spectra_jacobian.npy",derivatives(np.zeros(7),.059))
    elif a.stage=="mass":
        run(a.mass)
    else:
        import plik_data
        t=np.loadtxt(plik_data.fetch("Dl_planck2015fit.dat"))
        dl=np.zeros((2509,4))
        idx=t[:,0].astype(int)
        good=idx<2509
        dl[idx[good],:]=t[good][:,[1,3,3,2]]
        hi=white(P["chol"],primary_theory(dl)-P["data"])
        lo=(P["low_win"]@dl[:,0]-P["low_data"])/P["low_err"]
        np.testing.assert_allclose([-.5*(hi@hi),-.5*(hi@hi+lo@lo)],
                                   [-291.33481235418026,-293.95586501795134],rtol=1e-10)
        print("Published Plik-lite likelihood checks passed")
