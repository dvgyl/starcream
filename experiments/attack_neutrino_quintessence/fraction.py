"""Profile the primary or joint data at a fixed scalar fraction and cutoff redshift."""
import argparse
import camb
import numpy as np
from scipy.optimize import brentq
from models import CUTOFF, build, extra_size, initial
from profiles import fit
from sky import BASE, HERE, PRIORS, SCALE, configure, predictions, read, residual, save


def fixed_sky(x, branch, cutoff, target, primary_only=True):
    y = np.r_[x, np.zeros(extra_size("canonical")-len(CUTOFF)+1)]
    def background(amp):
        y[-1] = amp
        p = build(y, "canonical", branch, (cutoff,))
        configure(p)
        b = camb.get_background(p)
        f = float(b.get_Omega("de", b.get_derived_params()["zstar"]))
        return p, f
    if target:
        # Use a bracket and a root of the background equation at the CAMB z_star.
        hi = max(.02, target*65)
        while background(hi)[1] < target:
            hi *= 1.22
            if hi > 15:
                raise ValueError("Cannot bracket the requested fraction.")
        amp = brentq(lambda val: background(val)[1]-target, 0., hi, xtol=2.e-7)
        p, frac = background(amp)
    else:
        p, frac = background(0.)
    b = camb.get_results(p)
    inp, aux = predictions(b)
    if target and abs(aux["fstar"]-target)>3.e-7:
        raise ValueError("The spectra missed the specified last-scattering fraction.")
    r = residual(inp, x[6])
    # The first 32 coordinates represent BAO and the lensing reconstruction.
    if primary_only:
        r[:32] = 0.
    aux.update(H0=p.H0, tau=float(BASE[5]+SCALE[5]*x[5]))
    return r, aux


def run(cutoff, targets, joint):
    name = ("joint_fraction_" if joint else "fraction_")+f"{int(cutoff)}.json"
    rows = read(HERE/name) if (HERE/name).exists() else []
    j0 = np.load(HERE/"response_CPL.npz")["j"][:,:7].copy()
    if not joint:
        j0[:32] = 0.
    branch = "NO"
    for target in targets:
        if any(abs(row["target"]-target) < 1.e-10 for row in rows):
            continue
        closest = min(rows,key=lambda r:abs(r["target"]-target)) if rows else None
        x = np.array(closest["x"]) if closest else initial("lambda", branch)
        ev = lambda x, family, b: fixed_sky(x, b, cutoff, target,not joint)
        row, _ = fit("lambda",branch,x,j0,PRIORS[0],evaluator=ev,maxiter=11)
        row.update(target=target, cutoff_z=cutoff, objective="joint" if joint else "615 primary bands plus calibration and optical depth")
        rows.append(row)
        save(name,sorted(rows,key=lambda r:r["target"]))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("cutoff", type=float)
    p.add_argument("target", nargs="+", type=float)
    p.add_argument("--joint",action="store_true")
    args = p.parse_args()
    run(args.cutoff,args.target,args.joint)

