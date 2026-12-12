"""Evaluate the archived likelihood with CAMB 2.0.5."""
import json
import sys
from pathlib import Path

import camb
import numpy as np
from scipy.special import expit

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "cosmology_breakthrough"
sys.path.insert(0, str(SOURCE))
from calibrate import BASE, BC, LC, LENS, PRIORS, ROWS, SCALE, Y, Z, params, white
from spectra_profile import P, primary_theory
from physical_floors import masses

if camb.__version__ != "2.0.5":
    raise RuntimeError("Use CAMB 2.0.5.")

MASS = {"zero": 0., "NO": masses("NO", 0.), "IO": masses("IO", 0.)}
FILES = {"zero": "spectra_0.000.json", "NO": "spectra_NO_0.json", "IO": "spectra_IO_0.json"}
BLOCKS = {"BAO": slice(0, 13), "lensing": slice(13, 32), "high_ell": slice(32, 645),
          "low_TT": slice(645, 647), "calibration": slice(647, 648)}


def read(path):
    return json.loads(path.read_text())


def save(name, value):
    path = HERE / name
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def lcdm_start(branch, prior=0):
    row = read(SOURCE / FILES[branch])[prior]
    return np.r_[(np.array(row["pars"]) - BASE) / SCALE, (row["cal"] - 1) / .0025]


def original_history(label):
    from flexible_geometry import TRANS, WIDTH, MU
    if label == "pulse":
        row = min(read(SOURCE / "early_history.json")["0.06"]["refined_candidates"],
                  key=lambda r: r["chi2"])
        ob, oc, h0, g, zt, u0 = row["params"]
        a = np.geomspace(1.e-7, 1, 3400)
        u = -np.log(a)
        early = expit(15*(u-u0))*expit(15*(np.log(1701)-u))
        late = expit(35*(np.log1p(zt)-u))
        w = -1 + 1.e-8 + (2-3.e-8)*early + (g/3)*(1-early)*late
        return (ob*.001, oc*.01, h0), a, w
    item = read(SOURCE / f"flexible_{label}_0.060.json")
    trans = np.r_[TRANS, np.log([3.5, 401, 5001])]
    widths = np.r_[np.full(len(TRANS), WIDTH), .012, .16, .18]
    gamma = np.r_[item["late_gamma"], item["early_gamma"], .00001]
    base = np.linspace(0, np.log(1.e7), 6000)
    near = np.concatenate([v + np.linspace(-9, 9, 49)*s for v, s in zip(trans, widths)])
    u = np.unique(np.r_[base, near[(near > 0) & (near < base[-1])]])[::-1]
    value = np.full_like(u, gamma[0])
    for target, alpha in zip(gamma[1:], expit((u[:, None]-trans)/widths).T):
        value += (target-value)*alpha
    return (MU[1], MU[2], 100*item["h"]), np.exp(-u), value-1


def configure(p, accuracy=4, boost=1., nonlinear=True):
    p.set_accuracy(AccuracyBoost=boost)
    p.set_for_lmax(4000, lens_output_margin=1250, lens_potential_accuracy=accuracy,
                   nonlinear=nonlinear)
    p.NonLinearModel.set_params(halofit_version="mead2016")


def predictions(b):
    dl = b.get_lensed_scalar_cls(lmax=3001, CMB_unit="muK")
    pp = b.get_lens_potential_cls(lmax=3001)[:, 0]
    der = b.get_derived_params()
    dh = 299792.458 / (der["rdrag"] * b.hubble_parameter(Z))
    dm = b.comoving_radial_distance(Z) / der["rdrag"]
    dv = np.cbrt(Z*dm**2*dh)
    bao = np.array([dict(DH_over_rs=dh[i], DM_over_rs=dm[i], DV_over_rs=dv[i])[row[2]]
                    for i, row in enumerate(ROWS)])
    spec = np.vstack([dl[:, 0], dl[:, 3], dl[:, 1], dl[:, 2], pp*np.pi/2])
    lens = np.einsum("bsl,sl->b", LENS["response"], spec) - LENS["offset"]
    high = primary_theory(dl)
    low = P["low_win"] @ dl[:2509, 0]
    aux = {"zstar": der["zstar"], "rdrag": der["rdrag"], "rstar": der["rstar"],
           "theta100": der["thetastar"], "fstar": float(b.get_Omega("de", der["zstar"]))}
    if any(not np.isfinite(arr).all() for arr in (bao, lens, high, low)):
        raise ValueError("CAMB produced a nonfinite observable.")
    return (bao, lens, high, low), aux


def residual(inputs, cal_x):
    bao, lens, high, low = inputs
    cal = 1 + .0025*cal_x
    return np.r_[white(BC, bao-Y), white(LC, lens-LENS["data"]),
                 white(P["chol"], high/cal**2-P["data"]),
                 (low/cal**2-P["low_data"])/P["low_err"], cal_x]


def parts(r):
    return {key: float(r[s] @ r[s]) for key, s in BLOCKS.items()}

