"""Exact audit of the Fonseca et al. (2021) grid PDFs (Zenodo 4773599).

Usage: python3 -I audit_fonseca.py DATA_DIR OUT_JSON

DATA_DIR holds the eight gridPDFs.*.npz archives. For each archive the script
checks normalization, non-finite and negative values, edge occupancy and the
credible-interval lists. It then runs the exact closed-cell transport between
every released 1D table and the matching marginal of every 2D table.
"""
import json
import os
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exact_transport as et  # noqa: E402
import safe_npz  # noqa: E402

VARIANTS = ["DMX3.0", "DMX6.5", "DMXhybrid", "ModelAveraged",
            "noGLS.DMX3.0", "noGLS.DMX6.5", "noGLS.DMXhybrid", "noGLS.ModelAveraged"]
# Axis order of each plane, as established by the marginal checks.
PLANES = {
    "pdf2D_M2M1": ("M2", "M1"),
    "pdf2D_M2COSI": ("M2", "COSI"),
    "pdf2D_M1COSI": ("M1", "COSI"),
    "pdf2D_DISTM1": ("DIST", "M1"),
    "pdf2D_DISTM2": ("DIST", "M2"),
    "pdf2D_DISTCOSI": ("DIST", "COSI"),
}
AXES = ["M1", "M2", "COSI", "DIST"]
SIGMA_LEVELS = [0.022750131948179195, 0.15865525393145707, 0.5, 0.8413447460685429, 0.9772498680518208]


def load(data_dir, v):
    path = os.path.join(data_dir, "gridPDFs.J0740+6620.%s.npz" % v)
    return safe_npz.load(path)["grid_PDF_data"]


def exact_sum(arr):
    s = sum(et.to_int(x) for x in np.asarray(arr).ravel() if x != 0.0)
    return Fraction(s, 1 << et.SCALE)


def credible_check(x, p, ci):
    """Return the rule match of the released credible values against pdf p."""
    c = np.cumsum(p) / p.sum()
    rule = [float(x[int(np.argmin(np.abs(c - lv)))]) for lv in SIGMA_LEVELS]
    released = [float(t) for t in ci]
    return {"released": released, "argmin_abs_cdf_minus_level": rule, "match": rule == released}


def audit_variant(d):
    res = {"arrays": {}, "planes": {}, "credible_intervals": {}}
    for k, x in d.items():
        if isinstance(x, np.ndarray) and x.dtype.kind == "f" and x.size > 1:
            res["arrays"][k] = {
                "shape": list(x.shape),
                "nonfinite": int((~np.isfinite(x)).sum()),
                "negative": int((x < 0).sum()),
                "nonzero": int((x != 0).sum()),
            }
            if k.startswith("pdf"):
                s = exact_sum(x)
                res["arrays"][k]["exact_sum_float"] = float(s)
                res["arrays"][k]["sum_minus_one"] = float(s - 1)
                if x.ndim == 1:
                    res["arrays"][k]["edge_values"] = [float(x[0]), float(x[-1])]
                else:
                    occ = x > 0
                    res["arrays"][k]["edge_occupied"] = {
                        "first_row": bool(occ[0].any()), "last_row": bool(occ[-1].any()),
                        "first_col": bool(occ[:, 0].any()), "last_col": bool(occ[:, -1].any()),
                    }
    for name in AXES:
        res["credible_intervals"][name] = credible_check(d[name], d["pdf_" + name], d["credible_interval_" + name])
    for plane, (row_ax, col_ax) in PLANES.items():
        g = d[plane]
        for keep, ax in ((0, row_ax), (1, col_ax)):
            a = et.exact_marginal(g, keep)
            b = et.ints(d["pdf_" + ax])
            r = et.transport(d[ax], a, b)
            res["planes"]["%s|%s" % (plane, ax)] = et.as_json(r)
    return res


def main():
    data_dir, out = sys.argv[1], sys.argv[2]
    loaded = {v: load(data_dir, v) for v in VARIANTS}
    ref = loaded["DMX3.0"]
    grids_equal = {ax: all(np.array_equal(loaded[v][ax], ref[ax]) for v in VARIANTS) for ax in AXES}
    result = {"grids_identical_across_files": grids_equal, "variants": {}}
    for v in VARIANTS:
        result["variants"][v] = audit_variant(loaded[v])
        print(v, "done", flush=True)
    with open(out, "w") as f:
        json.dump(result, f, indent=1)


if __name__ == "__main__":
    main()
