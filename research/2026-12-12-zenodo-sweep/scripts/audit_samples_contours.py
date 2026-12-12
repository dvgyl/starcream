"""Audit NICER mass-radius releases that ship samples together with contours.

Usage: python3 -I audit_samples_contours.py DATA_DIR OUT_JSON

For each release the script reads the posterior samples and the credible-region
contours, then checks:
  - finite values, and mass and radius inside physical ranges;
  - each contour is one closed polygon, and inner contours lie inside outer ones;
  - the sample fraction inside each contour, against the stated level;
  - for Zenodo 10519473, the weighted samples against the equal-weight samples.
Point-in-polygon uses the even-odd rule with exact edge crossings in binary64.
"""
import json
import os
import sys

import numpy as np


def load(path, cols):
    a = np.loadtxt(path, comments="#")
    return {name: a[:, i] for i, name in enumerate(cols) if name}


def inside(px, py, poly):
    """Even-odd point-in-polygon test for many points against one closed polygon."""
    order = np.argsort(py, kind="stable")
    ys = py[order]
    xs = px[order]
    parity = np.zeros(len(px), dtype=bool)
    x0, y0 = poly[:-1, 0], poly[:-1, 1]
    x1, y1 = poly[1:, 0], poly[1:, 1]
    for a, b, c, d in zip(x0, y0, x1, y1):
        if b == d:
            continue
        lo, hi = (b, d) if b < d else (d, b)
        i = np.searchsorted(ys, lo, side="left")
        j = np.searchsorted(ys, hi, side="left")  # half-open [lo, hi)
        if i == j:
            continue
        yy = ys[i:j]
        xcross = a + (yy - b) * (c - a) / (d - b)
        hit = xs[i:j] < xcross
        parity[i:j] ^= hit
    out = np.zeros(len(px), dtype=bool)
    out[order] = parity
    return out


def polygon_area(poly):
    x, y = poly[:, 0], poly[:, 1]
    return float(0.5 * abs(np.dot(x[:-1], y[1:]) - np.dot(x[1:], y[:-1])))


def contour_checks(contours):
    res = {}
    for lvl, poly in contours.items():
        st = np.hypot(*np.diff(poly, axis=0).T)
        res[lvl] = {
            "points": int(len(poly)),
            "finite": bool(np.isfinite(poly).all()),
            "closed": bool(np.allclose(poly[0], poly[-1])),
            "max_step_over_median": float(st.max() / np.median(st)),
            "area_km_Msun": polygon_area(poly),
        }
    levels = sorted(contours)
    nest = {}
    for a, b in zip(levels[:-1], levels[1:]):
        inner = contours[a]
        ok = inside(inner[:, 0], inner[:, 1], contours[b])
        nest["%s_in_%s" % (a, b)] = float(ok.mean())
    res["nesting_fraction_of_inner_vertices_inside_outer"] = nest
    return res


def coverage(R, M, contours, w=None):
    out = {}
    for lvl, poly in sorted(contours.items()):
        ok = inside(R, M, poly)
        frac = float(ok.mean()) if w is None else float(w[ok].sum() / w.sum())
        out[lvl] = {"nominal": float(lvl), "fraction_inside": frac, "difference": frac - float(lvl)}
    return out


RELEASES = [
    {"record": 22163155, "name": "J1614-2230 (Mauviard et al. 2026)",
     "samples": "x/J1614_STU_40kLP_0p03SE_0p1ET_mrsamples_post_equal_weights", "cols": ["M", "R"],
     "contours": {"0.68": "x/J1614_STU_68.txt", "0.95": "x/J1614_STU_95.txt", "0.99": "x/J1614_STU_99.txt"},
     "contour_cols": ["R", "M"]},
    {"record": 23041300, "name": "J0437-4715 (Stammler et al. 2026)",
     "samples": "x/J0437_MR_headline_samples_and_contours/J0437_MR_post_equal_weights.dat", "cols": ["M", "R"],
     "contours": {"0.683": "x/J0437_MR_headline_samples_and_contours/J0437_CI68.txt",
                  "0.954": "x/J0437_MR_headline_samples_and_contours/J0437_CI95.txt",
                  "0.997": "x/J0437_MR_headline_samples_and_contours/J0437_CI99.txt"},
     "contour_cols": ["R", "M"]},
    {"record": 17380576, "name": "J0614-3329 X-PSI (2025)",
     "samples": "x/Headline_Contours_and_Samples/samples/J0614_ST+PDT_Headline_MR_samples_post_equal_weights.dat",
     "cols": ["M", "R"],
     "contours": {"0.68": "x/Headline_Contours_and_Samples/contours/J0614_STPDT_68.txt",
                  "0.95": "x/Headline_Contours_and_Samples/contours/J0614_STPDT_95.txt",
                  "0.99": "x/Headline_Contours_and_Samples/contours/J0614_STPDT_99.txt"},
     "contour_cols": ["R", "M"]},
    {"record": 10519473, "name": "J0740+6620 (Salmi et al. 2024)",
     "samples": "x/mr_samples_and_contours/J0740_gamma_NxX_lp40k_se001_mrsamples_post_equal_weights.dat",
     "cols": ["M", "R"],
     "weighted": "x/mr_samples_and_contours/J0740_gamma_NxX_lp40k_se001_wmrsamples.dat",
     "contours": {"0.683": "x/mr_samples_and_contours/J0740_gamma_NxX_lp40k_se001_contour_radius_mass_683.txt",
                  "0.954": "x/mr_samples_and_contours/J0740_gamma_NxX_lp40k_se001_contour_radius_mass_954.txt",
                  "0.997": "x/mr_samples_and_contours/J0740_gamma_NxX_lp40k_se001_contour_radius_mass_997.txt"},
     "contour_cols": ["R", "M"]},
    {"record": 22131748, "name": "J0614-3329 Illinois-Maryland (2026), contours only",
     "contours": {"0.68": "contour68_mr.txt", "0.95": "contour95_mr.txt"}, "contour_cols": ["M", "R"]},
    {"record": 3473466, "name": "J0030+0451 Illinois-Maryland (Miller et al. 2019), 2-spot samples only",
     "samples": "J0030_2spot_RM.txt", "cols": ["R", "M"]},
]


def weighted_quantiles(x, w, qs):
    o = np.argsort(x)
    c = np.cumsum(w[o])
    c /= c[-1]
    return [float(x[o][np.searchsorted(c, q)]) for q in qs]


def audit(data_dir, rel):
    base = os.path.join(data_dir, str(rel["record"]))
    out = {"name": rel["name"]}
    S = None
    if "samples" in rel:
        S = load(os.path.join(base, rel["samples"]), rel["cols"])
        R, M = S["R"], S["M"]
        out["samples"] = {
            "n": int(len(R)),
            "nonfinite": int((~np.isfinite(R)).sum() + (~np.isfinite(M)).sum()),
            "mass_range": [float(M.min()), float(M.max())],
            "radius_range": [float(R.min()), float(R.max())],
            "quantiles_M": [float(v) for v in np.quantile(M, [0.025, 0.16, 0.5, 0.84, 0.975])],
            "quantiles_R": [float(v) for v in np.quantile(R, [0.025, 0.16, 0.5, 0.84, 0.975])],
        }
    if "contours" in rel:
        C = {}
        for lvl, f in rel["contours"].items():
            a = np.loadtxt(os.path.join(base, f), comments="#")
            cols = rel["contour_cols"]
            C[lvl] = np.column_stack([a[:, cols.index("R")], a[:, cols.index("M")]])
        out["contours"] = contour_checks(C)
        if S is not None:
            out["coverage_equal_weight"] = coverage(S["R"], S["M"], C)
    if "weighted" in rel:
        W = load(os.path.join(base, rel["weighted"]), ["w", "M", "R"])
        w = W["w"]
        ess = float(w.sum() ** 2 / (w ** 2).sum())
        qs = [0.025, 0.16, 0.5, 0.84, 0.975]
        out["weighted"] = {
            "n": int(len(w)),
            "weight_sum": float(w.sum()),
            "negative_weights": int((w < 0).sum()),
            "effective_sample_size": ess,
            "quantiles_M": weighted_quantiles(W["M"], w, qs),
            "quantiles_R": weighted_quantiles(W["R"], w, qs),
        }
        if "contours" in out:
            out["coverage_weighted"] = coverage(W["R"], W["M"], C, w)
        # Kolmogorov distance between weighted CDF and the equal-weight empirical CDF
        for v in ("M", "R"):
            grid = np.quantile(S[v], np.linspace(0.001, 0.999, 999))
            o = np.argsort(W[v])
            cw = np.cumsum(w[o]) / w.sum()
            Fw = np.interp(grid, W[v][o], cw)
            Fe = np.searchsorted(np.sort(S[v]), grid, side="right") / len(S[v])
            out["weighted"]["ks_vs_equal_weight_" + v] = float(np.max(np.abs(Fw - Fe)))
        n_eq = len(S["M"])
        out["weighted"]["ks_95pct_reference"] = float(1.358 * np.sqrt(1.0 / n_eq + 1.0 / ess))
    return out


def main():
    data_dir, out_path = sys.argv[1], sys.argv[2]
    res = {}
    for rel in RELEASES:
        res[str(rel["record"])] = audit(data_dir, rel)
        print(rel["record"], "done", flush=True)
    with open(out_path, "w") as f:
        json.dump(res, f, indent=1)


if __name__ == "__main__":
    main()
