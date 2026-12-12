"""Replay the regridding rule of Zenodo 4773599 and split the incompatibility.

Usage: python3 -I mechanism_fonseca.py DATA_DIR OUT_JSON

Rule tested (two steps), applied to pdf2D_M2COSI[M2, cos i]:
  1. For each M2 row, map every cos i node to M1 through the mass function,
     multiply the density by |d cos i / d M1|, and assign the sample to the
     nearest M1 node. Each occupied M1 node gets the arithmetic mean of its
     samples. Samples with zero density count in the mean.
  2. Set the highest occupied M1 node of the row to zero.
The same rule with |d M2 / d M1| at fixed cos i is tested on pdf2D_M1COSI.
The script compares each replay with the released plane, then runs the exact
closed-cell transport for three variants: the replay, the replay without
step 2, and a mass-conserving nearest-node transport.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exact_transport as et  # noqa: E402
import safe_npz  # noqa: E402

MODELS = ["DMX3.0", "DMX6.5", "DMXhybrid"]


def load(data_dir, v):
    return safe_npz.load(os.path.join(data_dir, "gridPDFs.J0740+6620.%s.npz" % v))["grid_PDF_data"]


def regrid_m2m1(d, drop=True, mode="mean"):
    M1, M2, C, f = d["M1"], d["M2"], d["COSI"], d["massfunc"]
    P = d["pdf2D_M2COSI"]
    S = np.sqrt(1 - C ** 2)
    h = M1[1] - M1[0]
    out = np.zeros((len(M2), len(M1)))
    removed = 0.0
    for j in range(len(M2)):
        m1 = np.sqrt((M2[j] * S) ** 3 / f) - M2[j]
        b = np.rint((m1 - M1[0]) / h).astype(int)
        ok = (b >= 0) & (b < len(M1))
        if mode == "mean":
            jac = (2.0 / 3.0) * S ** 2 / ((m1 + M2[j]) * C)
            s = np.bincount(b[ok], weights=(P[j] * jac)[ok], minlength=len(M1))
            c = np.bincount(b[ok], minlength=len(M1))
            row = np.where(c > 0, s / np.maximum(c, 1), 0.0)
        else:  # mass-conserving: move each cell's mass to the nearest M1 node
            row = np.bincount(b[ok], weights=P[j][ok], minlength=len(M1))
        if drop and (row > 0).any():
            top = np.max(np.nonzero(row > 0)[0])
            removed += row[top]
            row[top] = 0.0
        out[j] = row
    return out, removed


def regrid_m1cosi(d, drop=True):
    M1, M2, C, f = d["M1"], d["M2"], d["COSI"], d["massfunc"]
    P = d["pdf2D_M2COSI"]
    h = M1[1] - M1[0]
    out = np.zeros((len(M1), len(C)))
    for k in range(len(C)):
        s = np.sqrt(1 - C[k] ** 2)
        m1 = np.sqrt((M2 * s) ** 3 / f) - M2
        dm1 = 1.5 * np.sqrt(s ** 3 * M2 / f) - 1.0
        jac = 1.0 / np.abs(dm1)
        b = np.rint((m1 - M1[0]) / h).astype(int)
        ok = (b >= 0) & (b < len(M1))
        sm = np.bincount(b[ok], weights=(P[:, k] * jac)[ok], minlength=len(M1))
        c = np.bincount(b[ok], minlength=len(M1))
        col = np.where(c > 0, sm / np.maximum(c, 1), 0.0)
        if drop and (col > 0).any():
            col[np.max(np.nonzero(col > 0)[0])] = 0.0
        out[:, k] = col
    return out


def tv(a, b):
    return float(0.5 * np.abs(a / a.sum() - b / b.sum()).sum())


def closed_cell(d, plane, axis_name, keep):
    a = et.exact_marginal(plane, keep)
    b = et.ints(d["pdf_" + axis_name])
    return et.as_json(et.transport(d[axis_name], a, b))


def main():
    data_dir, out = sys.argv[1], sys.argv[2]
    res = {}
    for group, models, avg in (("GLS", MODELS, "ModelAveraged"),
                               ("noGLS", ["noGLS." + m for m in MODELS], "noGLS.ModelAveraged")):
        per = {}
        summed = None
        for v in models:
            d = load(data_dir, v)
            rep, removed = regrid_m2m1(d, drop=True)
            keep, _ = regrid_m2m1(d, drop=False)
            mc, _ = regrid_m2m1(d, drop=False, mode="mass")
            rel = d["pdf2D_M2M1"]
            m1c = regrid_m1cosi(d)
            dM1 = d["M1"][1] - d["M1"][0]
            dM2 = d["M2"][1] - d["M2"][0]
            unit = rep / (rep.sum() * dM1 * dM2)
            summed = unit if summed is None else summed + unit
            per[v] = {
                "m2m1_replay_tv": tv(rep, rel),
                "m2m1_replay_mask_equal": bool(np.array_equal(rep > 0, rel > 0)),
                "m2m1_occupied_cells": int((rel > 0).sum()),
                "m2m1_removed_share_of_pre_deletion_grid": float(removed / keep.sum()),
                "m1cosi_replay_tv": tv(m1c, d["pdf2D_M1COSI"]),
                "m1cosi_replay_mask_equal": bool(np.array_equal(m1c > 0, d["pdf2D_M1COSI"] > 0)),
                "closed_cell": {},
            }
            for label, grid in (("released", rel), ("replay_drop", rep), ("replay_keep_all_bins", keep),
                                ("mass_conserving_nearest_node", mc)):
                per[v]["closed_cell"][label] = {
                    "M1": closed_cell(d, grid, "M1", 1)["unmatched_float"],
                    "M2": closed_cell(d, grid, "M2", 0)["unmatched_float"],
                }
            # cos i axis of pdf2D_M1COSI: the Jacobian mean changes column totals
            per[v]["m1cosi_cosi_axis_tv"] = tv(d["pdf2D_M1COSI"].sum(0), d["pdf_COSI"])
            per[v]["m1cosi_cosi_axis_closed_cell"] = closed_cell(d, d["pdf2D_M1COSI"], "COSI", 1)["unmatched_float"]
            print(v, per[v]["m2m1_replay_tv"], per[v]["closed_cell"], flush=True)
        da = load(data_dir, avg)
        rel = da["pdf2D_M2M1"]
        res[group] = {
            "models": per,
            "average_equals_sum_of_unit_integral_replays_tv": tv(summed, rel),
            "average_max_rel_dev_cells_above_1e-9_of_peak": float(np.max(np.abs(
                summed[rel > 1e-9 * rel.max()] / rel[rel > 1e-9 * rel.max()] - 1))),
            "average_mask_equal": bool(np.array_equal(summed > 0, rel > 0)),
            "average_sum_over_499sq": float(rel.sum() / 499 ** 2),
        }
        print(group, res[group]["average_equals_sum_of_unit_integral_replays_tv"], flush=True)
    with open(out, "w") as f:
        json.dump(res, f, indent=1)


if __name__ == "__main__":
    main()
