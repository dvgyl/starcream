"""Construct smooth witnesses for the 16-component geometry objective."""
import json
import camb
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import minimize
from scipy.special import expit
from calibrate import ROOT, BC, Z, ROWS, Y, white
from verify import C3,EARLY

MU=np.array(EARLY,float)
CHOL=np.linalg.cholesky(np.array(C3,float))
NODES=np.r_[0,np.unique(Z)]
# Five independent values of w per observed redshift interval.
EDGES=np.unique(np.concatenate([np.linspace(np.log1p(a),np.log1p(b),6)
                                for a,b in zip(NODES,NODES[1:])]))
TRANS=np.unique(np.r_[EDGES[1:-1],np.log1p([.57275,1.41551])])
WIDTH=.0007


def pars(h,mass):
    p=camb.CAMBparams()
    p.set_cosmology(H0=100*h,ombh2=MU[1],omch2=MU[2],mnu=mass,num_massive_neutrinos=3,nnu=3.044)
    return p


def cumulative_weights(u):
    u=np.asarray(u)[:,None]
    ramp=WIDTH*(np.logaddexp(0,(u-TRANS)/WIDTH)-np.logaddexp(0,-TRANS/WIDTH))
    return np.column_stack([u-ramp[:,0:1],ramp[:,:-1]-ramp[:,1:],ramp[:,-1]])


def solve_late(h,mass):
    # Resolve each transition in the integration mesh.
    u=np.unique(np.r_[np.linspace(0,EDGES[-1],3201),EDGES,TRANS,np.log1p(Z)])
    z=np.expm1(u)
    a=np.exp(-u)
    W=cumulative_weights(u)
    ref=camb.get_background(pars(h,mass))
    dens=ref.get_background_densities(a,vars=["tot","de"])
    matter=(dens["tot"]-dens["de"])/(a**4*dens["tot"][0])
    phi0=dens["de"][0]/dens["tot"][0]
    idx=np.searchsorted(u,np.log1p(Z))
    dz=np.diff(z)
    def vg(p,aux=False):
        q0=p[0]
        rho=phi0*np.exp(3*(W@p[1:]))
        e2=matter+rho
        q=q0/np.sqrt(e2)
        m=np.r_[0,np.cumsum(dz*(q[:-1]+q[1:])/2)]
        if aux:
            return 2997.92458/(h*q0)
        dq=np.column_stack([q/q0,(-1.5*q*rho/e2)[:,None]*W])
        dm=np.vstack([np.zeros(dq.shape[1]),np.cumsum(dz[:,None]*(dq[:-1]+dq[1:])/2,axis=0)])
        obs=[]
        grad=[]
        for k,(_,_,kind) in zip(idx,ROWS):
            if kind=="DV_over_rs":
                v=np.cbrt(z[k]*m[k]**2*q[k])
                obs.append(v)
                grad.append(v*(2*dm[k]/m[k]+dq[k]/q[k])/3)
            elif kind=="DH_over_rs":
                obs.append(q[k])
                grad.append(dq[k])
            else:
                obs.append(m[k])
                grad.append(dm[k])
        r=white(BC,obs-Y)
        return r,solve_triangular(BC,grad,lower=True)
    bounds=[(22,42)]+[(.0001,2-.0001)]*W.shape[1]
    def obj(p):
        r,j=vg(p)
        return r@r,2*r@j
    sol=minimize(obj,np.r_[30,np.full(W.shape[1],.7)],jac=True,bounds=bounds,method="L-BFGS-B",
                 options={"ftol":1e-14,"gtol":1e-9,"maxiter":5000,"maxls":60})
    refine=minimize(obj,sol.x,jac=True,bounds=bounds,method="SLSQP",
                    options={"ftol":1e-12,"maxiter":1000})
    best=min([sol,refine],key=lambda v:v.fun)
    return best.x,vg(best.x,True),float(best.fun)


def sky(p,h,mass,early,n=3000,boost=1):
    # Add two smooth transitions above the largest BAO redshift.
    # The density remains continuous at each transition.
    trans=np.r_[TRANS,np.log(3.5),np.log(401),np.log(5001)]
    widths=np.r_[np.full(len(TRANS),WIDTH),.012,.16,.18]
    gamma=np.r_[p[1:],early[0],early[1],.00001]
    base=np.linspace(0,np.log(1.e7),n)
    near=np.concatenate([v+np.linspace(-9,9,49)*w for v,w in zip(trans,widths)])
    u=np.unique(np.r_[base,near[(near>0)&(near<base[-1])]])
    a=np.exp(-u[::-1])
    weights=expit((u[::-1,None]-trans)/widths)
    # Smoothly interpolate successive plateaus. Each blend preserves the bounds.
    value=np.full_like(a,gamma[0])
    for target,alpha in zip(gamma[1:],weights.T):
        value=value+(target-value)*alpha
    w=value-1
    conf=pars(h,mass)
    conf.set_accuracy(AccuracyBoost=boost)
    conf.set_dark_energy_w_a(a,w,dark_energy_model="fluid")
    b=camb.get_background(conf)
    d=b.get_derived_params()
    m=b.comoving_radial_distance(Z)/d["rdrag"]
    q=299792.458/(b.hubble_parameter(Z)*d["rdrag"])
    v=np.cbrt(Z*m*m*q)
    obs=[dict(DM_over_rs=m[i],DH_over_rs=q[i],DV_over_rs=v[i])[r[2]] for i,r in enumerate(ROWS)]
    r=white(BC,obs-Y)
    e=white(CHOL,np.array([.01*d["thetastar"],MU[1],MU[2]])-MU)
    wmin,wmax=w.min(),w.max()
    if boost>1:
        # Recover each CAMB cubic from four values and check its stationary points.
        loga=np.log(a)
        f=np.array([0.,1/3,2/3,1.])
        ax=loga[:-1,None]+np.diff(loga)[:,None]*f
        _,vals=b.get_dark_energy_rho_w(np.exp(ax).ravel())
        coeff=vals.reshape(-1,4)@np.linalg.inv(np.vander(f,4)).T
        for poly in coeff:
            for root in np.roots(np.polyder(poly)):
                if abs(root.imag)<1e-11 and 0<root.real<1:
                    value=np.polyval(poly,root.real)
                    wmin,wmax=min(wmin,value),max(wmax,value)
        if wmin < -1 or wmax>1:
            raise ValueError("Equation of state exceeds the canonical range")
    return dict(chi2=float(r@r+e@e),bao=float(r@r),early=float(e@e),rdrag=d["rdrag"],
                rstar=d["rstar"],zstar=d["zstar"],theta=.01*d["thetastar"],
                scalar_at_zstar=float(b.get_Omega("de",d["zstar"])),w_range=[wmin,wmax])


def main(h,mass):
    p,rd,chi=solve_late(h,mass)
    print("late",h,mass,rd,chi,flush=True)
    def res(x):
        vals=sky(p,h,mass,x)
        return np.log([vals["rdrag"]/rd,vals["theta"]/MU[0]])
    def jac(x):
        delta=.00015*np.eye(2)
        return np.array([(res(x+v)-res(x-v))/.0003 for v in delta]).T
    # Backtrack if CAMB cannot find the drag epoch for a trial history.
    options=[]
    for start in [[.96,1.56],[.90,1.28],[.98,1.45],[.8,1.40],[1.0,.9],[.6,1.0]]:
        x=np.array(start)
        try:
            r=res(x)
        except camb.CAMBError:
            continue
        for _ in range(25):
            options.append((float(r@r),x.copy()))
            if np.linalg.norm(r)<3e-8:
                break
            try:
                step=np.linalg.solve(jac(x),-r)
            except (camb.CAMBError,np.linalg.LinAlgError):
                break
            for fraction in (1.,.5,.25,.125,.0625,.03125):
                proposal=np.clip(x+fraction*step,.0002,1.9998)
                try:
                    trial=res(proposal)
                except camb.CAMBError:
                    continue
                if trial@trial < r@r:
                    x,r=proposal,trial
                    break
            else:
                break
        if options and min(v[0] for v in options)<1e-14:
            break
    if not options:
        raise ValueError("CAMB did not solve recombination for the proposed histories")
    x=min(options,key=lambda v:v[0])[1]
    primary=sky(p,h,mass,x)
    refined=sky(p,h,mass,x,6000,1.7)
    out=dict(h=h,mass=mass,target_rd=rd,late_chi2=chi,q0=p[0],late_gamma=p[1:].tolist(),
             early_gamma=x.tolist(),witness=primary,refined=refined)
    (ROOT/f"flexible_{h:g}_{mass:.3f}.json").write_text(json.dumps(out,indent=2)+"\n")
    print("live",h,mass,refined,flush=True)


if __name__=="__main__":
    import sys
    main(float(sys.argv[1]),float(sys.argv[2]))
