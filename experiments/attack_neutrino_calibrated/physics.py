"""Evaluate CAMB spectra and the joint data residual at physical parameters."""
import json
from functools import lru_cache

import camb
import numpy as np
from camb import constants
from scipy.special import expit

from observations import DATA, HERE, KNOTS, catalogs, white

if camb.__version__ != "2.0.5":
    raise RuntimeError("Use CAMB 2.0.5.")
BASE = np.array([.0224, .119, 1.041, 2.935, .966, .055])
SCALE = np.array([.00016, .0013, .00032, .008, .005, .007])
FAMILIES = ("LCDM", "canonical", "nonphantom", "crossing")
SIZE = {"LCDM": 0, "canonical": 3, "nonphantom": 2, "crossing": 2}
MASS_NODES = np.array([0., .004, .012, .026, .05, .085, .14, .24, .45, .8])
BASIS_Z = np.linspace(0, np.log(1.e8), 1100)
BASIS_Z = np.unique(np.r_[BASIS_Z, np.linspace(0, 2, 400)])
sw = expit((BASIS_Z[:, None] - np.log1p([.30, .80, 2.33])) / .065)
WINDOWS = np.column_stack((1-sw[:, 0], sw[:, 0]-sw[:, 1], sw[:, 1]-sw[:, 2]))
WINDOWS = (1-1.e-4)*WINDOWS + 1.e-4/3
A_GRID = np.exp(-BASIS_Z[::-1])


def masses(branch, m0):
    if m0 < 0 or not np.isfinite(m0):
        raise ValueError("Invalid lightest mass.")
    if branch == "zero":
        if m0 != 0:
            raise ValueError("The massless reference requires m0 = 0.")
        return np.zeros(3)
    sq = {"NO": [0, .0000749, .002513], "IO": [.002484-.0000749, .002484, 0]}
    return np.sqrt(np.array(sq[branch]) + m0**2)


@lru_cache(maxsize=512)
def density(m):
    p = camb.CAMBparams()
    p.set_cosmology(H0=67, mnu=m, num_massive_neutrinos=1, nnu=3.044)
    return p.omnuh2


def build(x, family, branch, m0, degenerate=False):
    ob, oc, theta, amp, ns, tau = BASE + SCALE * x[:6]
    mass = masses(branch, m0)
    p = camb.CAMBparams()
    p.set_cosmology(H0=67, ombh2=ob, omch2=oc, mnu=mass.sum(),
                    num_massive_neutrinos=3 if mass.sum() else 0, nnu=3.044, tau=tau)
    if np.any(mass) and not degenerate:
        rho = np.array([density(float(m)) for m in mass if m > 0])
        n = len(rho)
        p.num_nu_massless = (3-n)*3.044/3
        p.num_nu_massive = p.nu_mass_eigenstates = n
        p.nu_mass_degeneracies = [3.044/3]*n
        p.nu_mass_numbers = [1]*n
        p.nu_mass_fractions = rho/rho.sum()
        p.omnuh2 = rho.sum()
    if family == "canonical" and np.any(x[8:]):
        if min(x[8:]) < 0 or max(x[8:]) > 2:
            raise ValueError("The scalar density slope is outside its domain.")
        w = (WINDOWS @ x[8:] - 1)[::-1].copy()
        p.set_dark_energy_w_a(A_GRID, w, dark_energy_model="fluid")
        p.DarkEnergy.cs2 = 1.
    elif family in ("nonphantom", "crossing") and np.any(x[8:]):
        w0, wi = x[8:] - 1
        if family == "nonphantom" and min(w0, wi) < -1:
            raise ValueError("The CPL endpoints violate the non-phantom bound.")
        # The PPF perturbation model is continuous through w = -1.
        if wi <= 0:
            p.set_dark_energy(w=w0, wa=wi-w0, cs2=1., dark_energy_model="ppf")
        else:
            p.set_dark_energy_w_a(A_GRID, wi + (w0-wi)*A_GRID, dark_energy_model="ppf")
            p.DarkEnergy.cs2 = 1.
    p.InitPower.set_params(As=1.e-10*np.exp(amp+2*tau), ns=ns)
    low = 100*np.sqrt(ob+oc+p.omnuh2+.00005) + .04
    p.set_H0_for_theta(theta/100, theta_H0_range=(low, 180), est_H0=67)
    return p, mass


@lru_cache(maxsize=1)
def data():
    plik = dict(np.load(DATA/"plik.npz"))
    lens = dict(np.load(DATA/"lens_response.npz"))
    rows = [s.split() for s in (DATA/"mean.txt").read_text().splitlines() if s and not s.startswith("#")]
    return (plik, lens, np.array([float(r[0]) for r in rows]),
            np.array([float(r[1]) for r in rows]), [r[2] for r in rows],
            np.linalg.cholesky(np.loadtxt(DATA/"cov.txt")),
            np.linalg.cholesky(lens["cov"]/lens["hartlap"]))


def primary(dl, plik):
    w = plik["win"]
    return np.r_[w @ dl[:2509, 0], w[:199] @ dl[:2509, 3], w[:199] @ dl[:2509, 1]]


def evaluate(x, family, branch, m0, degenerate=False, boost=1., tests=False):
    x = np.asarray(x)
    p, mass = build(x, family, branch, m0, degenerate)
    p.set_accuracy(AccuracyBoost=boost)
    p.set_for_lmax(4000, lens_output_margin=1250, lens_potential_accuracy=4, nonlinear=True)
    p.NonLinearModel.set_params(halofit_version="mead2016")
    bg = camb.get_results(p)
    plik, lens, z, bao_y, labels, bc, lc = data()
    physical = bg.get_lensed_scalar_cls(lmax=3001, CMB_unit="muK")
    pp = bg.get_lens_potential_cls(lmax=3001)[:, 0]
    al = 1 + .1*x[7]
    dl = physical if al == 1 else bg.get_partially_lensed_cls(al, lmax=3001, CMB_unit="muK")
    rd = bg.get_derived_params()["rdrag"]
    dm = bg.comoving_radial_distance(z)/rd
    dh = 299792.458/(bg.hubble_parameter(z)*rd)
    distances = dict(DM_over_rs=dm, DH_over_rs=dh, DV_over_rs=np.cbrt(z*dm**2*dh))
    bao = np.array([distances[label][i] for i, label in enumerate(labels)])
    # The full lensing-reconstruction response always uses physical spectra.
    spec = np.vstack((physical[:, 0], physical[:, 3], physical[:, 1], physical[:, 2], pp*np.pi/2))
    reconstruction = np.einsum("bsl,sl->b", lens["response"], spec)-lens["offset"]
    cal = 1 + .0025*x[6]
    low = plik["low_win"] @ dl[:2509, 0]
    knots = bg.comoving_radial_distance(KNOTS)
    sne = [sn.residual(knots) for sn in catalogs()]
    r = np.r_[white(bc, bao-bao_y), white(lc, reconstruction-lens["data"]),
              white(plik["chol"], primary(dl, plik)/cal**2-plik["data"]),
              (low/cal**2-plik["low_data"])/plik["low_err"], x[6], *sne]
    if not np.isfinite(r).all():
        raise ArithmeticError("Nonfinite data residual.")
    tn = constants.k_B/constants.eV * p.TCMB * (4/11)**(1/3) * (3.044/3)**.25
    recovered = (np.array(bg.nu_masses)[:p.nu_mass_eigenstates]*tn).tolist()
    meta = dict(H0=p.H0, tau=float(BASE[5]+SCALE[5]*x[5]), Alens=float(al),
                masses_eV=mass.tolist(), recovered_massive_eV=recovered,
                N_eff=float(p.N_eff), rdrag_Mpc=rd, theta100=bg.get_derived_params()["thetastar"])
    if tests:
        meta["sn_chi2_interpolation_error"] = {
            sn.name: float(v @ v - q @ q) for v, sn in zip(sne, catalogs())
            for q in [sn.direct(bg)]}
        unity = bg.get_partially_lensed_cls(1., lmax=3001, CMB_unit="muK")
        meta["unit_relensing_max_uK2"] = float(np.max(abs(unity - physical)))
    return r, meta


def save_json(name, value):
    path = HERE/name
    temp = path.with_name(path.name + ".part")
    temp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temp.replace(path)


def center(family):
    x = [.7, -.8, 1., -.25, .8, 2., .55, 0.]
    shape = {"LCDM": [], "nonphantom": [0., 0.], "canonical": [0., 0., 0.],
             "crossing": [.32, -.65]}[family]
    return np.array(x + shape)


def box(family, open_cpl_endpoints=False):
    # Fixed nuisance ranges for the numerical search and proper Bayesian priors.
    low = [-18., -20., -16., -18., -18., (0.-BASE[5])/SCALE[5], -15., -10.]
    high = [18., 20., 16., 18., 18., (1.-BASE[5])/SCALE[5], 15., 30.]
    if family == "canonical":
        low += [0.]*3
        high += [2.]*3
    elif family in ("crossing", "nonphantom"):
        if open_cpl_endpoints:
            low += [-np.inf, -np.inf] if family == "crossing" else [0., 0.]
            high += [np.inf, np.inf]
        else:
            low += [-3., -8.] if family == "crossing" else [0., 0.]
            high += [4., 2.5]
    return np.array(low), np.array(high)

