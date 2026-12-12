"""Audit released quantile tables, KDE density grids and population curves.

Usage: python3 -I audit_tables.py DATA_DIR OUT_JSON

Checks:
  - Legred et al. (2021) quantile tables (Zenodo 5555376): every column must be
    nondecreasing in the quantile level; no non-finite values.
  - Twin-star tables (Zenodo 18996933): the 2.5/16/50/84/97.5% columns must be
    nondecreasing in each row; rows with missing values are counted.
  - NANOGrav ceffyl KDE grids (Zenodo 21844115 and 10519423): exp(density)
    must integrate to 1 on the log10(rho) grid; edge density is reported; the
    two copies inside the 12.5-year archive must be identical.
  - GWTC-3 neutron-star mass curves (Zenodo 11254021): grid normalization,
    quantile order, grid coverage of the m_max samples, and a rebuild of the
    mean curve from the released hyperposterior samples.
"""
import glob
import hashlib
import json
import math
import os
import sys

import numpy as np


def trapz(y, x):
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def legred(base):
    out = {}
    for f in sorted(glob.glob(os.path.join(base, "x/Quantiles/Quantiles/*/*.csv"))):
        a = np.genfromtxt(f, delimiter=",", skip_header=1)
        q, v = a[:, 0], a[:, 1:]
        dif = np.diff(v, axis=0)
        out[os.path.basename(f)] = {
            "quantile_rows": int(len(q)),
            "quantile_levels_increasing": bool(np.all(np.diff(q) > 0)),
            "columns": int(v.shape[1]),
            "nonfinite": int((~np.isfinite(v)).sum()),
            "decreasing_steps": int((dif < 0).sum()),
            "largest_decrease": float(-dif.min()) if (dif < 0).any() else 0.0,
        }
    return out


def twin(base):
    out = {}
    for f in sorted(glob.glob(os.path.join(base, "x/data/fig[267]*.txt"))):
        a = np.genfromtxt(f, skip_header=1)
        v = a[:, 1:]
        full = np.isfinite(v).all(axis=1)
        dif = np.diff(v[full], axis=1)
        out[os.path.basename(f)] = {
            "rows": int(len(a)),
            "rows_with_missing_values": int((~full).sum()),
            "rows_with_decreasing_quantiles": int((dif < 0).any(axis=1).sum()),
        }
    return out


def ceffyl(dirs):
    out = {}
    for label, d in dirs.items():
        den = np.load(os.path.join(d, "density.npy"), allow_pickle=False)
        g = np.load(os.path.join(d, "log10rhogrid.npy"), allow_pickle=False)
        D = den.reshape(-1, den.shape[-1])
        P = np.exp(D)
        integ = np.array([trapz(p, g) for p in P])
        peak = P.max(axis=1)
        out[label] = {
            "shape": list(den.shape),
            "grid": [float(g[0]), float(g[-1]), int(len(g))],
            "nonfinite": int((~np.isfinite(den)).sum()),
            "integral_min": float(integ.min()),
            "integral_max": float(integ.max()),
            "bins_with_left_edge_at_least_half_peak": int((P[:, 0] >= 0.5 * peak).sum()),
            "max_right_edge_over_peak": float((P[:, -1] / peak).max()),
        }
    return out


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def gwtc3(base):
    path = os.path.join(base, "x/analyses/NeutronStarMass/NeutronStarMass.json")
    with open(path) as f:
        d = json.load(f)
    erf = np.vectorize(math.erf)
    out = {}
    for key, v in d.items():
        s = {k: np.array(x, float) for k, x in v["posterior samples"].items()}
        pop = {k: np.array(x, float) for k, x in v["posterior population distribution"].items()}
        ppd = {k: np.array(x, float) for k, x in v["posterior predictive distribution"].items()}
        m = pop["mass"]
        lo, hi = s["mmin"][:, None], s["mmax"][:, None]
        inside = (m >= lo) & (m <= hi)
        if "alpha" in s:
            P = np.where(inside, m ** s["alpha"][:, None], 0.0)
        else:
            mu, sg = s["mu"][:, None], s["sigma"][:, None]
            P = np.where(inside, np.exp(-0.5 * ((m - mu) / sg) ** 2), 0.0)
        P = P / np.array([trapz(p, m) for p in P])[:, None]
        rebuilt = P.mean(axis=0)
        out[key] = {
            "hyper_samples": int(len(lo)),
            "mass_grid": [float(m[0]), float(m[-1]), int(len(m))],
            "max_mmax_sample": float(hi.max()),
            "grid_covers_all_mmax": bool(hi.max() <= m[-1]),
            "integral_population_mean": trapz(pop["mean"], m),
            "integral_ppd_mean": trapz(ppd["mean"], m),
            "nonfinite": int(sum((~np.isfinite(x)).sum() for x in pop.values())),
            "negative": int(sum((x < 0).sum() for x in pop.values())),
            "quantiles_ordered": bool(np.all(pop["5th percentile"] <= pop["median"])
                                      and np.all(pop["median"] <= pop["95th percentile"])),
            "rebuilt_mean_max_abs_diff_over_peak": float(np.max(np.abs(rebuilt - pop["mean"])) / pop["mean"].max()),
        }
    kde = glob.glob(os.path.join(base, "x/analyses/AdaptiveKDE/Datafiles/*/*.txt"))
    for f in kde:
        a = np.loadtxt(f)
        out["AdaptiveKDE:" + os.path.basename(f)[:40]] = {
            "rows": int(len(a)),
            "nonfinite": int((~np.isfinite(a)).sum()),
            "p5_le_p50_le_p95": bool(np.all(a[:, 2] <= a[:, 3]) and np.all(a[:, 3] <= a[:, 4])),
        }
    return out


def main():
    data_dir, out_path = sys.argv[1], sys.argv[2]
    j = lambda *p: os.path.join(data_dir, *p)  # noqa: E731
    ng12 = {"ng12p5_ceffyl": j("10519423", "x", "ng12p5_ceffyl"),
            "ng12p5_ceffyl (nested copy)": j("10519423", "x", "data", "taylor_group", "william_lamb", "analyses",
                                             "NANOGrav", "NG12p5", "freespec", "ceffyl_files", "ext")}
    ng15 = {os.path.basename(p): p for p in sorted(glob.glob(j("21844115", "x", "ceffyl_data", "*")))}
    copies_identical = all(
        sha(os.path.join(ng12["ng12p5_ceffyl"], f)) == sha(os.path.join(ng12["ng12p5_ceffyl (nested copy)"], f))
        for f in os.listdir(ng12["ng12p5_ceffyl"]))
    res = {
        "5555376": legred(j("5555376")),
        "18996933": twin(j("18996933")),
        "21844115": ceffyl(ng15),
        "10519423": dict(ceffyl(ng12), copies_identical=copies_identical),
        "11254021": gwtc3(j("11254021")),
    }
    with open(out_path, "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps(res, indent=1)[:6000])


if __name__ == "__main__":
    main()
