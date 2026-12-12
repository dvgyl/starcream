"""Evaluate and profile the archived sky and distance likelihoods with CAMB 2.0.5."""
from contextlib import contextmanager
import fcntl
from functools import lru_cache
import hashlib
import sys
import camb
import numpy as np
from likelihood import DATA, HERE, load_samples

SOURCE = HERE.parent / 'attack_neutrino_quintessence'
sys.path.insert(0, str(SOURCE))
import sky

if camb.__version__ != '2.0.5':
    raise RuntimeError('This experiment uses CAMB 2.0.5.')
for name in ('plik.npz', 'lens_response.npz'):
    if hashlib.file_digest((DATA/name).open('rb'), 'sha256').digest() != hashlib.file_digest(
            (sky.SOURCE/name).open('rb'), 'sha256').digest():
        raise ValueError('The archived likelihood differs from the data directory.')

SAMPLES = load_samples()
# Use the acoustic amplitude ln(10^10 A_s) - 2 tau to reduce degeneracy.
NAMES = ['ombh2','omch2','H0','log_amp','ns','tau','cal','delta_neff',
         'delta_YHe','fde','w0_plus1','w_early_plus1','mnu','recfast_fudge']
BASE = np.array([.02254,.11775,68.4,2.9332,.9711,.062,1.0019,0,0,0,0,0,.06,1.125])
SCALE = np.array([.0002,.002,1,.01,.007,.007,.0025,.2,.025,.04,.25,.6,.07,.12])
LOW = np.array([.019,.09,54,2.78,.86,.018,.98,0,-.10,0,-.8,-2,.06,.60])
HIGH = np.array([.027,.16,82,3.09,1.10,.12,1.02,1.8,.10,.23,.8,.75,.55,1.65])
COMMON = list(range(7))
# Tabulated mixtures have a single specified perturbation closure.
FAMILIES = {
    'LCDM':([], 'none'), 'CPL':([10,11], 'none'), 'canonical_CPL':([10,11],'canonical'),
    'Neff':([7], 'none'), 'YHe':([8],'none'),'Recfast':([13],'none'),
    'axion':([9],'axion'), 'scalar':([9],'scalar'),
    'Neff_CPL':([7,10,11],'none'), 'fluid_EDE_CPL':([9,10,11],'mixture'),
    'fluid_EDE_canonical':([9,10,11],'canonical_mix'), 'axion_mnu':([9,12],'axion'),
    'scalar_mnu':([9,12],'scalar'),
    'Neff_YHe_CPL':([7,8,10,11],'none'),
}
CATALOGS = ('Pcal','Pshape','DES','Union')
BOUNDS = [0,649]
for name in CATALOGS:
    BOUNDS.append(BOUNDS[-1]+len(SAMPLES[name].z))
INDICES = {k: np.r_[np.arange(649),np.arange(BOUNDS[i+1],BOUNDS[i+2])]
           for i,k in enumerate(CATALOGS)}


def composite(p, a, f, zc, w0, wa, canonical):
    """Add analytic background densities and specify a single-fluid closure."""
    ac = 1/(1+zc)
    n = 4.5
    # CAMB returns the background species densities in a common a^4 normalization.
    ref = camb.get_background(p, no_thermo=True)
    dens = ref.get_background_densities(np.array([ac,1.]), ['tot','de'])
    other = (dens['tot'][0]-dens['de'][0]) / ac**4
    de0 = dens['de'][1]
    loglate = -3*(1+w0+wa)*np.log(a) + 3*wa*(a-1)
    at_c = ac**(-3*(1+w0+wa))*np.exp(3*wa*(ac-1))
    ratio = 2/(1+(1/ac)**n)
    # f is the injected share of the total at ac.
    e_c = f*(other+de0*at_c)/(1-f+f*ratio*at_c)
    early = 2*e_c/(1+(a/ac)**n)
    late = (de0-ratio*e_c)*np.exp(loglate)
    wl = w0+wa*(1-a)
    we = -1+(n/3)/(1+(ac/a)**n)
    w = (wl*late+we*early)/(late+early)
    if canonical:
        w = np.maximum(w,-1+1.e-9)
    p.set_dark_energy_w_a(a,w,dark_energy_model='fluid' if canonical else 'ppf')
    p.DarkEnergy.cs2=1.


def configure(x, mode, zc, accuracy):
    ob,oc,h,amp,ns,tau,cal,dn,dy,f,u,v,mass,fudge = BASE+SCALE*x
    p = camb.CAMBparams()
    settings = dict(H0=h, ombh2=ob, omch2=oc, nnu=3.044+dn, mnu=mass,
                    neutrino_hierarchy='degenerate',num_massive_neutrinos=1,tau=tau)
    p.set_cosmology(**settings)
    if dy:
        p.set_cosmology(**settings,YHe=p.YHe+dy)
    p.Recomb.RECFAST_fudge = fudge
    p.InitPower.set_params(As=np.exp(amp+2*tau)*1.e-10,ns=ns)
    w0,wa = u-1,v-u
    if mode == 'axion' and f > 1.e-9:
        e=camb.dark_energy.AxionEffectiveFluid()
        e.set_params(w_n=.5,fde_zc=f,zc=zc,theta_i=2.8)
        p.DarkEnergy=e
    elif mode == 'scalar' and f > 1.e-9:
        e=camb.dark_energy.EarlyQuintessence()
        e.set_params(n=3,theta_i=2.8,use_zc=True,zc=zc,fde_zc=f)
        p.DarkEnergy=e
    elif mode in ('mixture','canonical_mix') and f > 1.e-9:
        a=np.unique(np.r_[np.geomspace(1.e-9,1,870),np.linspace(.30,1,100)])
        composite(p,a,f,zc,w0,wa,mode=='canonical_mix')
    elif u or v:
        p.set_dark_energy(w=w0,wa=wa,dark_energy_model='fluid' if mode in
                          ('canonical','canonical_mix') else 'ppf')
    sky.configure(p,accuracy=accuracy)
    p.set_matter_power(redshifts=[0.], kmax=2., silent=True)
    # set_matter_power defaults to preserving the nonlinear prescription.
    p.NonLinear=camb.model.NonLinear_both
    return p


@contextmanager
def cpu_slot():
    """Run one CAMB calculation at a time in this experiment."""
    with (HERE/'.camb.lock').open('a') as stream:
        fcntl.flock(stream,fcntl.LOCK_EX)
        yield


@lru_cache(maxsize=40)
def live(coords, mode, zc, accuracy):
    with cpu_slot():
        return compute(coords,mode,zc,accuracy)


def compute(coords, mode, zc, accuracy):
    x=np.array(coords)
    p=configure(x,mode,zc,accuracy)
    b=camb.get_results(p)
    inp, info=sky.predictions(b)
    cal=(BASE+SCALE*x)[6]
    sky_r=sky.residual(inp,(cal-1)/.0025)
    tau=(BASE+SCALE*x)[5]
    r=[sky_r,[(tau-.054)/.007]]
    info.update(H0=float(p.H0),S8=float(b.get_sigma8_0()*np.sqrt(b.get_Omega('baryon')/.3+
                b.get_Omega('cdm')/.3+b.get_Omega('nu')/.3)),omega_c=float(p.omch2),
                ns=float(p.InitPower.ns),YHe=float(p.YHe),z_c=zc)
    # Interpolate D_M(z)/z, which is regular at z=0. Test against exact SN redshifts.
    from scipy.interpolate import CubicSpline
    grid=np.r_[0,np.geomspace(.0001,2.36,180)]
    ratio=b.comoving_radial_distance(grid[1:])/grid[1:]
    curve=CubicSpline(grid,np.r_[299792.458/p.H0,ratio])
    info['SN']={}
    for key in CATALOGS:
        s=SAMPLES[key]
        distance=curve(s.z)*s.z
        rr,shift=s.profile(distance)
        info['SN'][key]=dict(chi2=float(rr@rr),offset=shift)
        if key=='Pcal':
            info['SN'][key].update(s.split(distance))
        r.append(rr)
    out=np.concatenate(r)
    if not np.isfinite(out).all():
        raise ValueError('A predicted residual is nonfinite.')
    return out,info


def eval_point(x, mode, zc=4000, accuracy=1):
    # Standard backgrounds are independent of the EDE implementation and transition redshift.
    if x[9]<=1.e-8 and mode not in ('canonical','canonical_mix'):
        mode,zc='none',4000
    return live(tuple(x),mode,zc,accuracy)


def jacobian(x,mode,zc,indices,accuracy=1):
    r,_=eval_point(x,mode,zc,accuracy)
    deriv=np.zeros((len(r),len(x)))
    for i in indices:
        step=.18 if i<7 else .22
        if i==9: step=.35
        for delta in (step,-step,.2*step,-.2*step):
            val=BASE[i]+SCALE[i]*(x[i]+delta)
            if not LOW[i]<=val<=HIGH[i] or (mode in ('canonical','canonical_mix')
                                            and i in (10,11) and val<0):continue
            q=x.copy()
            q[i]+=delta
            try: s,_=eval_point(q,mode,zc,accuracy)
            except (camb.CAMBError,ValueError):continue
            deriv[:,i]=(s-r)/delta
            break
        else:
            with np.load(HERE/'sky_response.npz') as saved:
                deriv[:,i]=saved[mode] if i==9 and mode in saved else saved['base'][:,i]
            print('Used reference derivative',mode,zc,NAMES[i],flush=True)
    return deriv


def start_jac():
    path=HERE/'sky_response.npz'
    if path.exists():
        return dict(np.load(path))
    x=np.zeros(len(BASE))
    base=jacobian(x,'none',4000,[i for i in range(len(x)) if i!=9])
    cols={'base':base}
    for mode in ('axion','scalar','mixture','canonical_mix'):
        cols[mode]=jacobian(x,mode,4000,[9])[:,9]
    np.savez_compressed(path,**cols)
    return cols


if __name__=="__main__":
    start_jac()
