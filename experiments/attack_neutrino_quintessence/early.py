"""Evaluate the four published background histories with scalar perturbations."""
import argparse
import time
import camb
import numpy as np
from scipy.optimize import minimize_scalar
from sky import BASE, HERE, P, PRIORS, SCALE, configure, lcdm_start, original_history, params, parts, predictions, read, residual, save, white


def run(label, boost, nonlinear, amplitude, halofit):
    coordinates, a, w = original_history(label)
    x = lcdm_start("NO")
    x[:3] = (np.array(coordinates)-BASE[:3])/SCALE[:3]
    # The geometry fit did not specify the primordial spectrum or optical depth.
    p = params(x[:6], .060)
    p.set_dark_energy_w_a(a, w, dark_energy_model="fluid")
    p.DarkEnergy.cs2 = 1.
    configure(p, 4, boost, nonlinear)
    p.NonLinearModel.set_params(halofit_version=halofit)
    factor = 1.
    if amplitude == "fit":
        template = read(HERE / f"unlensed_{label}_0.971087_1.json")
        t = np.r_[white(P["chol"], template["high"]), template["low"]/P["low_err"]]
        y = np.r_[white(P["chol"], P["data"]), P["low_data"]/P["low_err"]]
        factor = (t@y)/(t@t)
        if factor <= 0:
            raise ValueError("The primary amplitude fit was not positive.")
        p.InitPower.As *= factor
    start = time.monotonic()
    b = camb.get_results(p)
    print("CAMB returned", label, time.monotonic()-start, flush=True)
    inp, aux = predictions(b)
    tau = (BASE+SCALE*x[:6])[5]
    tau_cost = ((tau-PRIORS[0][0])/PRIORS[0][1])**2
    def at(cal_x):
        r = residual(inp, cal_x)
        return float(r@r + tau_cost)
    choice = minimize_scalar(at, bounds=(-160, 280), method="bounded",
                             options={"xatol": 1.e-8})
    r = residual(inp, x[6])
    out = {"history": label, **aux, "accuracy_boost": boost, "nonlinear": nonlinear,
           "halofit": halofit, "amplitude_factor": factor, "As": p.InitPower.As,
           "x": x.tolist(), "parameters": (BASE+SCALE*x[:6]).tolist(),
           "tau_prior": PRIORS[0], "tau_cost": tau_cost, "chi2": at(x[6]),
           "parts": parts(r), "calibration_profile_chi2": choice.fun,
           "profile_calibration": 1+.0025*choice.x, "bandpower_high": inp[2].tolist(),
           "bandpower_low": inp[3].tolist(), "bandpower_lens": inp[1].tolist()}
    suffix = ("" if nonlinear else "_linear") + ("" if amplitude == "standard" else "_fit")
    suffix += ("" if halofit == "mead2016" else "_"+halofit) + ("" if boost == 1 else f"_boost{boost:g}")
    save(f"early_{label}{suffix}.json", out)
    print(label, aux, parts(r), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("history", choices=("0.68", "2", "5", "pulse"))
    parser.add_argument("--boost", type=float, default=1)
    parser.add_argument("--linear", action="store_true")
    parser.add_argument("--amplitude", choices=("standard","fit"), default="standard")
    parser.add_argument("--halofit", default="mead2016")
    args = parser.parse_args()
    run(args.history, args.boost, not args.linear, args.amplitude, args.halofit)

