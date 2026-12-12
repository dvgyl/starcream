#!/usr/bin/env python3
"""Replay the proof from the released arrays, integer certificates and field definitions."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("The proof requires Python assertions. Remove -O or -OO.")


def configure(data=None, vendor=None):
    if data is not None:
        os.environ["THEOREM_COSMOLOGY"] = str(Path(data).resolve())
    else:
        os.environ["THEOREM_COSMOLOGY"] = str(ROOT.parent / "Starcream/datasets/cosmology")
    library = Path(vendor).resolve() if vendor else ROOT.parent / "starcream-breakthrough-cosmo/vendor"
    if library.is_dir():
        sys.path.insert(0, str(library))
    sys.path.insert(0, str(ROOT))
    os.chdir(ROOT)
    for param, rel in [
        ("TMPDIR", "tmp"),
        ("HOME", "home"),
        ("MPLCONFIGDIR", "home/mpl"),
        ("XDG_CACHE_HOME", "home/cache"),
    ]:
        folder = ROOT / rel
        assert folder.resolve().is_relative_to(ROOT)
        folder.mkdir(parents=True, exist_ok=True)
        os.environ[param] = str(folder)
    for key in [
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "OMP_NUM_THREADS",
        "OMP_THREAD_LIMIT",
    ]:
        os.environ[key] = "1"


def reject(message):
    raise ValueError(message)


def checked_pairs(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        reject("Duplicate JSON field.")
    return result


def strict_json(raw):
    def finite(s):
        out = float(s)
        if not math.isfinite(out):
            reject("Nonfinite decimal.")
        return out

    return json.loads(raw, object_pairs_hook=checked_pairs, parse_constant=reject, parse_float=finite)


def read(path):
    return strict_json(Path(path).read_bytes())


def required_files():
    files = {f for pattern in ("*.py", "*.cpp", "*.json", "*.md") for f in Path().glob(pattern)}
    for folder in ("certificates", "sky", "seeds", "pr3", "provenance", "numeric"):
        files.update(f for f in Path(folder).rglob("*") if f.is_file())
    return files


def verify_digest(data, expected):
    if hashlib.sha256(data).hexdigest() != expected:
        reject("The SHA-256 digest differs.")


def manifest():
    entries = {}
    for line in Path("SHA256SUMS").read_text().splitlines():
        match = re.fullmatch(r"([a-f0-9]{64})  ([A-Za-z0-9_./+-]+)", line)
        assert match
        value, key = match.groups()
        path = Path(key)
        assert not path.is_absolute() and ".." not in path.parts and path.as_posix() == key
        assert path not in entries and path.resolve().is_relative_to(ROOT)
        entries[path] = value
    assert set(entries) >= required_files()
    for f, d in entries.items():
        try:
            verify_digest(f.read_bytes(), d)
        except ValueError:
            raise ValueError(f"File digest differs for {f}.") from None
        if f.suffix == ".json":
            read(f)
    print("SHA-256", len(entries), "files passed.", flush=True)
    return entries


def assert_same(a, b):
    # In particular, a boolean is not a valid integer certificate.
    if type(a) is not type(b):
        reject("Certificate type differs.")
    if isinstance(a, dict):
        if a.keys() != b.keys():
            reject("Certificate keys differ.")
        for key in a:
            assert_same(a[key], b[key])
    elif isinstance(a, list):
        if len(a) != len(b):
            reject("Certificate length differs.")
        for u, v in zip(a, b):
            assert_same(u, v)
    elif a != b:
        reject("Recomputed value differs.")


def field_proof(cat, L, rec):
    from smooth_bound import lower
    from upper import witness

    assert set(rec) == {"catalogue", "cap", "reference", "polynomial", "bound", "field", "primal"}
    assert cat == rec["catalogue"] == rec["reference"]["cat"]
    assert L == rec["cap"] == rec["reference"]["cap"] == rec["field"]["cap"] and type(rec["cap"]) == int
    assert rec["field"]["kind"] == "kg" and rec["reference"]["kind"] == "kg"
    test = rec["polynomial"]
    assert set(test) == {"rows", "dual", "R", "extra", "tangency"}
    assert len(test["tangency"]) == 2 and all(type(v) is int for v in test["tangency"] + test["extra"])
    assert set(rec["field"]) == {
        "kind",
        "cap",
        "params",
        "x0",
        "resolution",
        "samples",
        "floor",
        "offset",
    }
    assert type(rec["field"]["floor"]) == int
    actual = witness(cat, rec["field"])
    assert_same(rec["primal"], actual)
    assert actual["slope_max_upper"] < L * 10**9 and actual["X_over_B_upper"] <= 10**11
    bound = lower(cat, L, rec["reference"], test)
    assert_same(rec["bound"], bound)
    lo, hi = bound["lower"], actual["upper"]
    assert 0 < hi - lo <= 250000
    return lo, hi


def diagnostics(cat, L, rec, integrate):
    key = cat + str(L)
    primal = rec["primal"]
    log = read("numeric/" + key + "-ode.json")
    hi = read("numeric/" + key + "-precise.json")

    def check_ode(r):
        assert 0 <= r["X_relative_error"] < 1.2e-10 and r["velocity_error"] < 1.0e-8
        assert 0 < r["V_min"] and r["slope_sample_max"] < L
        assert primal["fixed_offset_lower"] - 1 < 1.0e6 * r["fixed_chi2"] < primal["upper"] + 1

    def check_precise(rows):
        for j, r in enumerate(rows):
            assert r["order"] == [12, 16][j] and r["minimum_potential"] > 0
            assert 0 <= r["density_relative"] < [1.0e-12, 1.54e-17][j]
            assert (
                r["time_absolute"] < [3.0e-11, 6.0e-16][j]
                and r["velocity_absolute"] < [2.0e-12, 4.0e-17][j]
            )
        assert len(rows) == 2

    check_ode(log)
    check_precise(hi)
    if integrate:
        from ode_check import integrate as run_ode
        from potential_precise import integrate_field

        q = run_ode(cat, rec["field"])
        check_ode(q)
        assert abs(q["fixed_chi2"] - log["fixed_chi2"]) < 5.0e-7
        rows = [integrate_field(cat, L, i, j) for i, j in [(6, 4), (8, 8)]]
        check_precise(rows)
        print("FIELD ODE", key, q["fixed_chi2"], rows[-1]["density_relative"], flush=True)


def compressed(integrate=False):
    from common import inputs, cats
    import cpl_bound
    from baseline import evaluate_set

    inputs()
    result = {}
    for cat in cats:
        ex = read("certificates/" + cat + "-examples.json")
        assert ex["catalogue"] == cat and set(ex["witnesses"]) == {"CPL", "LCDM", "switch"}
        ub = evaluate_set(cat, ex["witnesses"])
        assert_same(ex["primal"], ub)
        low, high = cpl_bound.verify(cat)
        assert high == ub["CPL"]["upper"]
        print("CPL", cat, low, high, "width", high - low, flush=True)
        if cat == "Pantheon":
            gap = low - ub["switch"]["upper"]
            assert gap >= 159798
            print("PANTHEON CPL MINUS UNCAPPED", gap, flush=True)
        for L in (1, 2):
            key = cat + str(L)
            rec = read("certificates/" + key + ".json")
            lo, hi = field_proof(cat, L, rec)
            assert lo > high
            print("SLOPE", key, lo, hi, "width", hi - lo, "minimum gap", lo - high, flush=True)
            diagnostics(cat, L, rec, integrate)
            result[key] = (lo, hi, lo - high)
    assert len(result) == 8 and len(cats) == 4
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", help="Directory with the original cosmology files.")
    parser.add_argument("--vendor", help="Directory with python-flint and optional CAMB.")
    parser.add_argument("--scope", choices=["all", "compressed", "sky", "hashes"], default="all")
    parser.add_argument(
        "--integrate", action="store_true", help="Repeat the independent Klein–Gordon integrations."
    )
    parser.add_argument(
        "--camb",
        nargs="*",
        help="Run CAMB again for the named cases or for all cases if no names follow.",
    )
    options = parser.parse_args()
    configure(options.data, options.vendor)
    manifest()
    if options.integrate and options.scope not in ("all", "compressed"):
        parser.error("The integration needs the compressed proof.")
    if options.camb is not None and options.scope not in ("all", "sky"):
        parser.error("CAMB needs the sky verification.")
    if options.scope in ("all", "compressed"):
        compressed(options.integrate)
    if options.scope in ("all", "sky"):
        import sky_certificate, release_check

        result = sky_certificate.verify()
        release_check.verified()
        assert result["summary"]["pr3"]["comparisons"]["pr3-Pantheon-switch"]["gap"][0] > 0
        assert result["summary"]["lite"]["comparisons"]["lite-Pantheon-switch"]["gap"][1] < 0
        if options.camb is not None:
            sky_certificate.regenerate(set(options.camb))
    if options.scope == "all":
        import theorem_tables

        theorem_tables.verify()
    print("PASS", options.scope, flush=True)


if __name__ == "__main__":
    main()
