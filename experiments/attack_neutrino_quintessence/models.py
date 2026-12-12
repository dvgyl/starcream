"""Specify the dark energy histories and their physical coordinates."""
from functools import lru_cache
import camb
import numpy as np
from scipy.special import expit
from sky import BASE, MASS, SCALE, configure, lcdm_start, params, predictions, residual

COARSE = (.25, .51, .82, 1.321, 2.33, 5.)
FINE = (.12, .295, .43, .51, .60, .706, .82, .934, 1.14, 1.321, 1.484, 1.85, 2.33, 5.)
CUTOFF = (500., 1700., 5000.)
THETA = 1.0410
DTHETA = .00032


@lru_cache(maxsize=4)
def basis(family, cutoffs=CUTOFF):
    edges = np.log1p(COARSE if family == "canonical" else FINE)
    width = .028 if family == "canonical" else .014
    u = np.unique(np.r_[np.linspace(0, np.log(1.e7), 700),
                        np.linspace(0, edges[-1]+1, 621)])
    right = expit((u[:, None]-edges)/width)
    left = np.column_stack([np.ones(len(u)), right[:, :-1]])
    switches = width*(np.logaddexp(0, (u[:, None]-edges)/width) -
                      np.logaddexp(0, -edges/width))
    integ = np.column_stack([u, switches[:, :-1]]) - switches
    # A stiff component stops growing into the past at each cutoff.
    edge = np.log1p(cutoffs)
    k = 12.
    def log_stiff(t):
        return 6*(t - (np.logaddexp(0, k*(t-edge))-np.logaddexp(0, -k*edge))/k)
    scale = .01*(.142*1091**3 + .0000418*1091**4)/.32
    early_rho = scale*np.exp(log_stiff(u[:, None])-log_stiff(np.log(1091.)))
    early_gamma = 2*expit(k*(edge-u[:, None]))
    return u, left-right, integ, early_rho, early_gamma


def shape(x, family, cutoffs=CUTOFF):
    u, windows, integ, rho_early, gamma_early = basis(family, cutoffs)
    split = windows.shape[1]
    late, early = x[:split], x[split:]
    # This smooth positive floor removes the fluid singularity at 1+w = 0.
    eps = min(2.e-5, .001*float(np.sum(x)))
    late_gamma = eps + (1-eps)*(windows@late)
    late_rho = (1-rho_early[0]@early)*np.exp(3*(eps*u+(1-eps)*(integ@late)))
    early_rho = rho_early*early
    gamma = (late_rho*late_gamma+(early_rho*gamma_early).sum(axis=1))/(late_rho+early_rho.sum(axis=1))
    if family in ("regular","turn"):
        gamma = eps+(1-eps)*gamma
    if family == "turn":
        u0=np.clip((u-.012)/.030,0,1)
        ramp=u0**3*(10-15*u0+6*u0**2)
        gamma=eps+(gamma-eps)*ramp
    return np.exp(-u[::-1]), (gamma-1)[::-1]


def extra_size(family):
    if family == "lambda":
        return 0
    if family == "CPL":
        return 2
    return len(COARSE if family == "canonical" else FINE) + len(CUTOFF)


def initial(family, branch, prior=0):
    x = lcdm_start(branch, prior)
    b = camb.get_background(params(x[:6], MASS[branch]))
    x[2] = (b.get_derived_params()["thetastar"]-THETA)/DTHETA
    return np.r_[x, np.zeros(extra_size(family))]


def build(x, family, branch, cutoffs=CUTOFF):
    t = x[:6].copy()
    t[2] = 0.
    p = params(t, MASS[branch])
    if family == "CPL":
        w0,wa=x[7]-1,x[8]-x[7]
        if x[8]<=1:
            p.set_dark_energy(w=w0,wa=wa,cs2=1.,dark_energy_model="ppf")
        else:
            # CAMB supports a table when its analytic CPL input rejects w0 + wa > 0.
            a=np.unique(np.r_[np.geomspace(1.e-9,1.,1400),np.linspace(.25,1.,241)])
            p.set_dark_energy_w_a(a,w0+wa*(1-a),dark_energy_model="ppf")
            p.DarkEnergy.cs2=1.
    elif family != "lambda" and np.any(x[7:] > 0):
        a,w = shape(x[7:], family, cutoffs)
        p.set_dark_energy_w_a(a, w, dark_energy_model="fluid")
        p.DarkEnergy.cs2 = 1.
    min_h0 = 100*np.sqrt(p.ombh2+p.omch2+p.omnuh2+.00005)+.03
    theta = (THETA+DTHETA*x[2])/100
    try:
        p.set_H0_for_theta(theta, theta_H0_range=(min_h0, 150.), est_H0=67.)
    except camb.CAMBParamRangeError:
        for left,right in ((55.,80.),(65.,95.),(45.,65.),(80.,125.),(150.,600.)):
            try:
                p.set_H0_for_theta(theta, theta_H0_range=(max(min_h0,left),right),
                                   est_H0=(left+right)/2)
                break
            except camb.CAMBParamRangeError:
                continue
        else:
            raise
    return p


def evaluate(x, family, branch, boost=1.):
    p = build(x, family, branch)
    configure(p, boost=boost)
    b = camb.get_results(p)
    inp, aux = predictions(b)
    aux.update(H0=p.H0, tau=float(BASE[5]+SCALE[5]*x[5]))
    return residual(inp, x[6]), aux


def domain(family):
    # First coordinates are scaled baryon density, cold density, angle, amplitude,
    # tilt, optical depth and calibration.
    lo = [-18., -20., -16., -18., -18., -6.4, -15.]
    hi = [18., 20., 16., 18., 18., 22., 15.]
    if family == "CPL":
        lo += [-3., -8.]
        hi += [4., 2.5]
    elif family != "lambda":
        n = extra_size(family)-len(CUTOFF)
        lo += [0.]*(n+len(CUTOFF))
        hi += [2.]*n+[12.]*len(CUTOFF)
    return np.array(lo), np.array(hi)

