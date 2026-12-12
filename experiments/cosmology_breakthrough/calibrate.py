"""Profile a compressed primary CMB likelihood in flat Lambda CDM."""
import argparse
import json
from functools import lru_cache
from pathlib import Path

import camb
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent
DATA = ROOT.parents[1]/"datasets/cosmology"
ROWS = [line.split() for line in (DATA/"mean.txt").read_text().splitlines() if line and not line.startswith("#")]
Z = np.array([float(r[0]) for r in ROWS])
Y = np.array([float(r[1]) for r in ROWS])
BC = np.linalg.cholesky(np.loadtxt(DATA/"cov.txt"))
PRIORS = ((.054,.007),(.058,.006),(.060,.015))
BASE = np.array([.0224,.119,68.2,2.935,.966,.055])
SCALE = np.array([.00016,.0013,1.,.008,.005,.007])
MODE = "base_Alens"
LENS = np.load(ROOT/"lens_response.npz")
LC = np.linalg.cholesky(LENS["cov"]/LENS["hartlap"])


@lru_cache(maxsize=80)
def eigen_densities(masses):
    result=[]
    for m in masses:
        if m>0:
            single=camb.CAMBparams()
            single.set_cosmology(H0=67,mnu=m,num_massive_neutrinos=1,nnu=3.044)
            result.append(single.omnuh2)
    return np.array(result)


def params(t, mass):
    ob, oc, h0, amp, tilt, tau = BASE+SCALE*t
    p = camb.CAMBparams()
    physical=isinstance(mass,tuple)
    total=sum(mass) if physical else mass
    p.set_cosmology(H0=h0, ombh2=ob, omch2=oc, mnu=total,
                    num_massive_neutrinos=3 if total else 0, nnu=3.044, tau=tau)
    if physical:
        rho=eigen_densities(mass)
        n=len(rho)
        p.num_nu_massless=(3-n)*3.044/3
        p.num_nu_massive=p.nu_mass_eigenstates=n
        p.nu_mass_degeneracies=[3.044/3]*n
        p.nu_mass_numbers=[1]*n
        p.nu_mass_fractions=rho/rho.sum()
        p.omnuh2=rho.sum()
    p.InitPower.set_params(As=1e-10*np.exp(amp+2*tau), ns=tilt)
    return p


def white(chol, delta):
    return solve_triangular(chol,delta,lower=True,check_finite=False)


def lens(t, mass, accuracy=1):
    p = params(t, mass)
    p.set_for_lmax(4000, lens_output_margin=1250, lens_potential_accuracy=accuracy, nonlinear=True)
    p.NonLinearModel.set_params(halofit_version="mead2016")
    sky = camb.get_results(p)
    dl = sky.get_lensed_scalar_cls(lmax=3001, CMB_unit="muK")
    kk = sky.get_lens_potential_cls(lmax=3001)[:,0]*np.pi/2
    spectra = np.vstack([dl[:,0],dl[:,3],dl[:,1],dl[:,2],kk])
    theory = np.einsum("bsl,sl->b",LENS["response"],spectra)-LENS["offset"]
    return white(LC,theory-LENS["data"])


@lru_cache(maxsize=4)
def primary(family):
    src = json.loads((ROOT/(family+"_primary.json")).read_text())
    return np.array(src["mean"]), np.linalg.cholesky(src["cov"])


def geometry(t, mass, family):
    ob, oc, _, amp, tilt, _ = BASE+SCALE*t
    bg = camb.get_background(params(t, mass))
    values = bg.get_derived_params()
    m = bg.comoving_radial_distance(Z)/values["rdrag"]
    h = 299792.458/(bg.hubble_parameter(Z)*values["rdrag"])
    v = np.cbrt(Z*m*m*h)
    prediction = [dict(DM_over_rs=m[i],DH_over_rs=h[i],DV_over_rs=v[i])[r[2]] for i,r in enumerate(ROWS)]
    centroid, chol = primary(family)
    early = np.array([.01*values["thetastar"],ob,oc,amp,tilt])
    return np.r_[white(BC,prediction-Y),white(chol,early-centroid)]


def jacobian():
    step = .6
    basis = np.eye(6)*step
    target = np.zeros(6)
    j = np.array([(lens(target+e,.059)-lens(target-e,.059))/(2*step) for e in basis]).T
    np.save(ROOT/"lens_jacobian.npy",j)


def run_mass(mass, accuracy):
    j = np.load(ROOT/"lens_jacobian.npy")
    center = np.zeros(6)
    center_lens = lens(center,mass,accuracy)
    records = []
    for family in [MODE, "base"]:
        for mean, sd in PRIORS:
            x = center.copy()
            at = center_lens.copy()
            jac = j.copy()
            for iteration in range(8):
                def residual(t):
                    tau = (BASE+SCALE*t)[5]
                    return np.r_[geometry(t,mass,family), at+jac@(t-x), (tau-mean)/sd]

                def derivative(t):
                    size = .025
                    e = np.eye(6)*size
                    g = np.zeros((18,6))
                    for i,v in enumerate(e[:3]):
                        g[:,i] = (geometry(t+v,mass,family)-geometry(t-v,mass,family))/(2*size)
                    for i,k in ((3,3),(4,4)):
                        g[13:,i] = white(primary(family)[1],np.eye(5)[k]*SCALE[i])
                    return np.vstack([g,jac,[0,0,0,0,0,SCALE[5]/sd]])
                sol = least_squares(residual,x,jac=derivative,xtol=1e-5,ftol=1e-8)
                shift = sol.x-x
                trial = lens(sol.x,mass,accuracy)
                mismatch = trial-at-jac@shift
                sep = np.linalg.norm(shift)
                if sep>1.e-5:
                    jac += np.outer(mismatch,shift)/(shift@shift)
                x, at = sol.x, trial
                if sep<.015 and np.linalg.norm(mismatch)<.002:
                    break
            r = residual(x)
            parts = [float(v@v) for v in (r[:13],r[13:18],at,r[-1:])]
            records.append(dict(mass=mass,family=family,tau_prior=[mean,sd],par=(BASE+SCALE*x).tolist(),
                                chi2=sum(parts),parts=parts,iterations=iteration+1,step=float(sep),
                                lens_accuracy=accuracy))
            print(mass,family,mean,parts,flush=True)
    out = ROOT/f"calibration_{mass:.3f}.json"
    out.write_text(json.dumps(records,indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage",choices=["jacobian","mass"])
    parser.add_argument("--mass",type=float,default=.059)
    parser.add_argument("--accuracy",type=int,default=4)
    args = parser.parse_args()
    if camb.__version__ != "2.0.5":
        raise RuntimeError("This calculation requires CAMB 2.0.5")
    if args.stage == "jacobian":
        jacobian()
    else:
        run_mass(args.mass,args.accuracy)
