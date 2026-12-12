"""Integrate the temperature and Weyl-potential sources along the line of sight."""
import argparse
import camb
import numpy as np
from scipy.special import spherical_jn
from sky import BASE, P, SCALE, configure, lcdm_start, original_history, params, save


def run(label, resolution):
    x = lcdm_start("NO")
    if label == "pulse":
        coords, a, w = original_history(label)
        x[:3] = (np.array(coords)-BASE[:3])/SCALE[:3]
    p = params(x[:6], .06)
    if label == "pulse":
        p.set_dark_energy_w_a(a,w,"fluid")
    p.DoLensing = False
    configure(p,1,1.,False)
    b = camb.get_background(p)
    eta0 = b.conformal_time(0)
    u = np.linspace(0,np.log(3501.),int(1200*resolution))
    eta = np.unique(np.r_[b.conformal_time(np.expm1(u)), np.linspace(eta0/110.,eta0,int(1450*resolution))])
    k = np.geomspace(4.e-6,.15,int(145*resolution))
    evo = b.get_time_evolution(k,eta,["T_source","Weyl"],lAccuracyBoost=2)
    therm = b.get_background_time_evolution(eta,["opacity","visibility"])
    attenuation = therm["visibility"]/therm["opacity"]
    phi = evo[:,:,1]/k[:,None]**2
    dphi = np.diff(phi,axis=1)
    dt = np.diff(eta)
    phi_weight = (attenuation[:-1]+attenuation[1:])/2
    eta_mid = (eta[1:]+eta[:-1])/2
    integrals = []
    for ell in range(2,16):
        j = spherical_jn(ell,k[:,None]*(eta0-eta)[None,:])
        temp = np.sum((j[:,1:]*evo[:,1:,0]+j[:,:-1]*evo[:,:-1,0])*dt[None,:]/2,axis=1)
        midj = spherical_jn(ell,k[:,None]*(eta0-eta_mid)[None,:])
        isw = np.sum(2*midj*dphi*phi_weight[None,:],axis=1)
        other = temp-isw
        primordial = p.scalar_power(k)
        norm = 2*ell*(ell+1)*(p.TCMB*1.e6)**2
        cls = [norm*np.trapezoid(primordial*y,x=np.log(k)) for y in
               (temp*temp,isw*isw,other*other,2*isw*other)]
        integrals.append(cls)
    window = P["low_win"][0,2:16]
    bands = window@np.asarray(integrals)
    print(label, resolution, "total, ISW, remainder, cross", bands, flush=True)
    save(f"isw_{label}_{resolution:g}.json",dict(resolution=resolution,ell=list(range(2,16)),
         columns=["total","ISW","remainder","cross"],Dl=integrals,first_low_bin=bands.tolist()))


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("label",choices=("lambda","pulse"))
    parser.add_argument("--resolution",type=float,default=1.)
    args=parser.parse_args()
    run(args.label,args.resolution)

