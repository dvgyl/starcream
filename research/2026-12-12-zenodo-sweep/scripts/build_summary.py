"""Collect the audit outputs into sweep_summary.json.

Usage: python3 -I build_summary.py DATA_DIR WORK_DIR OUT_JSON
"""
import json
import os
import sys

STATUS = {
    4773599: "FINDING",
    22163155: "PASS",
    23041300: "PASS",
    17380576: "PASS",
    10519473: "PASS",
    22131748: "PASS (structure only)",
    3473466: "NO-COMPARABLE-GRIDS",
    5555376: "PASS",
    18996933: "PASS",
    21844115: "PASS",
    10519423: "PASS",
    11254021: "PASS",
    3386449: "NO-COMPARABLE-GRIDS (screened)",
    4697625: "NO-COMPARABLE-GRIDS (screened)",
    6827537: "NO-COMPARABLE-GRIDS (screened)",
    8239000: "NO-COMPARABLE-GRIDS (screened)",
    4670689: "NO-COMPARABLE-GRIDS (screened)",
    10215109: "NO-COMPARABLE-GRIDS (screened)",
    17833896: "NO-COMPARABLE-GRIDS (screened)",
    20271881: "NO-COMPARABLE-GRIDS (screened)",
    25031116: "EXCLUDED (no licence stated)",
}


def load(path):
    with open(path) as f:
        return json.load(f)


def main():
    data_dir, work, out = sys.argv[1], sys.argv[2], sys.argv[3]
    records = []
    for rid, status in STATUS.items():
        m = load(os.path.join(data_dir, str(rid), "manifest.json"))
        records.append({
            "record": rid,
            "url": m["url"],
            "doi": m["doi"],
            "title": m["title"],
            "creators": m["creators"],
            "publication_date": m["publication_date"],
            "license": m["license"],
            "status": status,
            "downloaded_files": m["files"],
            "files_in_record": len(m["all_files"]),
        })
    fon = load(os.path.join(work, "fonseca_results.json"))
    mech = load(os.path.join(work, "fonseca_mechanism.json"))
    ver = load(os.path.join(work, "verify_results.json"))
    certificates = []
    for v, x in fon["variants"].items():
        for pair, cert in x["planes"].items():
            if cert["hall_cut"] is not None:
                plane, axis = pair.split("|")
                key = "%s|%s|%s" % (v, plane, axis)
                certificates.append({
                    "record": 4773599,
                    "file": "gridPDFs.J0740+6620.%s.npz" % v,
                    "plane": plane,
                    "axis": axis,
                    "comparison": "%s marginal of %s against pdf_%s" % (axis, plane, axis),
                    "independent_check_equal": ver["pairs"][key]["equals_audit_exactly"],
                    **cert,
                })
    passes = []
    for v, x in fon["variants"].items():
        for pair, cert in x["planes"].items():
            if cert["hall_cut"] is None:
                passes.append({"file": "gridPDFs.J0740+6620.%s.npz" % v, "pair": pair,
                               "unmatched_fraction": cert["unmatched_fraction"],
                               "total_variation_float": cert["total_variation_float"]})
    summary = {
        "method": {
            "closed_cell_rule": "node i owns [l_i, h_i] with ends at grid ends and exact midpoints; weight may move only between touching cells",
            "arithmetic": "every binary64 value converted exactly to an integer multiple of 2**-1074; flow, cut and fractions in exact integers",
            "optimality": "greedy flow deficit equals the deficiency of an explicit Hall set (union of source intervals); an independent Dinic max-flow with a residual-graph cut gives the same rational",
            "archive_reading": "literal pickle-opcode extraction; no pickled object is constructed or called",
        },
        "records": records,
        "fonseca_2021": {
            "grids_identical_across_files": fon["grids_identical_across_files"],
            "positive_certificates": certificates,
            "closed_cell_passes": passes,
            "credible_intervals": {v: x["credible_intervals"] for v, x in fon["variants"].items()},
            "normalization": {v: {k: a.get("exact_sum_float") for k, a in x["arrays"].items() if "exact_sum_float" in a}
                              for v, x in fon["variants"].items()},
            "mechanism": mech,
            "independent_check": {"exact_mismatches": ver["exact_mismatches"], "replay_tv_loops": ver["replay_tv"],
                                  "reader_buffers_match": ver["reader_buffers_match"]},
        },
        "nicer_samples_contours": load(os.path.join(work, "nicer_results.json")),
        "tables_kde_population": load(os.path.join(work, "tables_results.json")),
    }
    with open(out, "w") as f:
        json.dump(summary, f, indent=1, sort_keys=False)
    print("records", len(records), "certificates", len(certificates), "passes", len(passes))


if __name__ == "__main__":
    main()
