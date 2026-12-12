"""Record file hashes, software versions, and the scope of each result."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import subprocess
import sys

import starcream

HERE = Path(__file__).resolve().parent
PACKAGE = Path(starcream.__file__).resolve().parent
MANIFEST = HERE / "manifest.json"
EXTERNAL = (
    "__init__.py", "cli.py", "schema.py", "verifier.py", "solver.py",
    "qcd/__init__.py", "qcd/eos.py", "qcd/hebeler.csv", "qcd/integer_intervals.py",
    "qcd/validated_tov.py", "qcd/admit.py", "js/verify.mjs",
)
FORMATS = {".md", ".py", ".c", ".sh", ".png", ".json"}


def read(path):
    return json.loads(path.read_bytes())


def identity(path):
    data = path.read_bytes()
    return {"sha256": sha256(data).hexdigest(), "bytes": len(data)}


def artifacts():
    paths = [path for path in HERE.iterdir()
             if path.is_file() and not path.name.startswith(".")
             and path != MANIFEST and path.suffix in FORMATS]
    paths.extend(path for path in (HERE / "inputs").iterdir() if path.is_file())
    return {str(p.relative_to(HERE)): identity(p) for p in sorted(paths)}


def versions(libraries, extra_path):
    query = ("import importlib.metadata as m,json,sys; "
             "print(json.dumps({k:m.version(k) for k in sys.argv[1:]}))")
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(
        str(path) for path in (PACKAGE.parent, extra_path) if path)}
    result = subprocess.check_output([sys.executable, "-B", "-c", query, *libraries],
                                     env=env, text=True)
    return json.loads(result)


def validate_results():
    sources = read(HERE / "inputs" / "sources.json")
    for name, source in sources.items():
        props = identity(HERE / "inputs" / name)
        if any(source[key] != val for key, val in props.items()):
            raise ValueError(f"Input differs from its release hash: {name}")
    kernels = read(HERE / "verification.json")
    models = {p.name.removesuffix(".model.json") for p in HERE.glob("*.model.json")}
    certificates = {p.name.removesuffix(".certificate.json") for p in HERE.glob("*.certificate.json")}
    if certificates != models or certificates != set(kernels):
        raise ValueError("The verification results do not cover every model pair.")
    for case, result in kernels.items():
        declared = read(HERE / f"{case}.certificate.json")["model_sha256"]
        for language in ("python", "javascript"):
            if not result[language]["ok"] or result[language]["model_sha256"] != declared:
                raise ValueError(f"The {language} digest check failed for {case}.")
        if result["tamper_mutations_rejected"] < 1:
            raise ValueError(f"The tamper test is missing for {case}.")
    stellar = read(HERE / "interval_audit.json")
    interval_files = {p.name for p in HERE.glob("*.interval.json")}
    expected = {f"{row['case']}.{part}.interval.json" for row in stellar
                for part in ("heavy", "left", "right", "family")}
    if expected != interval_files or not all(r["byte_identical_replay"] for r in stellar):
        raise ValueError("The byte-for-byte replay does not cover all stellar intervals.")
    survey = read(HERE / "pareto_frontier.json")
    scores = read(HERE / "likelihood.json")
    if len(survey["models"]) != len(scores["log_components"]):
        raise ValueError("The likelihood index does not match the EOS catalog.")
    if {r["case"] for r in stellar} != {r["case"] for r in survey["certified_stars"]}:
        raise ValueError("The survey does not include every certified star.")
    if {r["case"] for r in stellar} != set(scores["witnesses"]):
        raise ValueError("The likelihood file does not cover every certified witness.")
    return {
        "v1_pairs": len(kernels), "rejected_tamper_mutations": sum(
            v["tamper_mutations_rejected"] for v in kernels.values()),
        "stellar_witnesses": len(stellar), "byte_identical_dyadic_records": len(expected),
        "arithmetic_grid_exponent": -256, "sampled_eos_rows": len(survey["models"]),
        "sampled_pareto_sets": len(survey["finite_frontiers"]),
        "scored_rows": sum(v is not None for v in scores["log_components"]),
        "matching_density_cells": len(read(HERE / "nt_phase_boundary.json")["cells"]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    files = artifacts()
    external = {key: identity(PACKAGE / key) for key in EXTERNAL}
    counts = validate_results()
    total = sum(row["bytes"] for row in files.values())
    if total + (MANIFEST.stat().st_size if MANIFEST.exists() else 0) >= 25_000_000:
        raise ValueError("The deliverables exceed the disk budget.")
    if args.check:
        saved = read(MANIFEST)
        if files != saved["files"] or external != saved["starcream_source_files"]:
            raise ValueError("A local result or external source differs from the manifest.")
        if counts != saved["verification"]:
            raise ValueError("The manifest counts differ from the checked results.")
        print(f"Checked {len(files)} delivered files, {len(external)} external sources, "
              f"{counts['v1_pairs']} certificate pairs and {counts['byte_identical_dyadic_records']} stellar records.")
        return
    from importlib.metadata import version
    manifest = {
        "title": "Bounds on the neutron-star conformal sound-speed limit",
        "entry_point": "bash reproduce.sh all",
        "check_saved_results": "bash reproduce.sh check",
        "replay_stellar_bounds": "bash reproduce.sh replay",
        "fetch_pinned_inputs": "bash reproduce.sh fetch",
        "report": "REPORT.md",
        "input_provenance": "inputs/sources.json",
        "models_and_certificates": "*.model.json and *.certificate.json share a case name",
        "software": {
            "platform": platform.platform(), "python": platform.python_version(),
            "python_executable": sys.executable, "starcream": version("starcream"),
            "starcream_source_root": str(PACKAGE),
            "stellar_and_figure_environment": versions(("numpy", "scipy", "matplotlib"), None),
            "endpoint_environment": versions(("numpy", "scipy", "python-flint"), os.environ["PHASE_ARB_DIR"]),
            "likelihood_environment": versions(("numpy", "scipy", "scikit-learn", "h5py"), os.environ["PHASE_SCORE_DIR"]),
            "node": subprocess.check_output(["node", "--version"], text=True).strip(),
            "c_compiler": subprocess.check_output(["cc", "--version"], text=True).splitlines()[0],
            "OMP_NUM_THREADS": 2, "OPENBLAS_NUM_THREADS": 2, "maximum_replay_workers": 2,
        },
        "interpretation": {
            "pareto_frontier.json": "Contains finite Pareto sets and certified stable stars. The arbitrary-core frontier is open.",
            "nt_phase_boundary.json": "Contains stellar bounds, exact thermodynamic exclusions, and trial extrema. Each model index refers to pareto_frontier.json.",
            "likelihood.json": "Contains finite profile scores under the stated observational surrogate and mass measure. An exact Bayes factor requires additional priors.",
            "interval_audit.json": "Summarizes physical stellar enclosures from local replay. Each stored integer endpoint is in units of 2^-256.",
            "verification.json": "Contains Python and JavaScript v1 kernel results and the mutations that the built-in tamper tests rejected.",
        },
        "verification": counts, "bytes_excluding_manifest": total,
        "starcream_source_files": external, "files": files,
    }
    MANIFEST.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Recorded {len(files)} files, {total:,} bytes excluding the manifest.")


if __name__ == "__main__":
    main()
