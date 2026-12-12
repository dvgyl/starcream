"""Compute the temperature transfer with the remapping by lensing disabled."""
import argparse
import camb
import numpy as np
from sky import BASE, SCALE, P, configure, lcdm_start, original_history, params, primary_theory, save


def run(label, tilt, boost):
    coords, a, w = original_history(label)
    x = lcdm_start("NO")
    x[:3] = (np.array(coords)-BASE[:3])/SCALE[:3]
    x[4] = (tilt-BASE[4])/SCALE[4]
    p = params(x[:6], .060)
    p.set_dark_energy_w_a(a, w, dark_energy_model="fluid")
    p.DarkEnergy.cs2 = 1.
    p.DoLensing = False
    configure(p, 1, boost, False)
    b = camb.get_results(p)
    dl = b.get_unlensed_scalar_cls(lmax=3001, CMB_unit="muK")
    if not np.isfinite(dl).all():
        raise ValueError("CAMB returned nonfinite temperature spectra.")
    high, low = primary_theory(dl), P["low_win"]@dl[:2509,0]
    row = {"model": label, "tilt": tilt, "boost": boost, "As": p.InitPower.As,
           "high": high.tolist(), "low": low.tolist()}
    print(label, "low temperature bins", low, "high TT range", high[:215].min(), high[:215].max(), flush=True)
    save(f"unlensed_{label}_{tilt:g}_{boost:g}.json", row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("label")
    parser.add_argument("--tilt", type=float, default=.9710873855618898)
    parser.add_argument("--boost", type=float, default=1.)
    args = parser.parse_args()
    run(args.label, args.tilt, args.boost)

