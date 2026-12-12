#!/usr/bin/env python3
"""Test both the package digests and the mathematical checks without editing the original files."""

from verify_theorem import (
    configure,
    manifest,
    read,
    strict_json,
    verify_digest,
    field_proof,
    assert_same,
)
from pathlib import Path
from copy import deepcopy
from hashlib import sha256
import argparse
import sys

counts = {}


def reject_case(group, fn, *args):
    try:
        fn(*args)
    except (ArithmeticError, AssertionError, ValueError, KeyError, TypeError):
        counts[group] = counts.get(group, 0) + 1
        return
    raise AssertionError("A damaged input passed the test for " + group)


def digests(entries):
    for f, value in entries.items():
        raw = bytearray(f.read_bytes())
        assert len(raw)
        raw[len(raw) // 2] ^= 1
        reject_case("Changed byte", verify_digest, raw, value)
        if f.parts[0] in ("certificates", "sky", "numeric", "seeds"):
            reject_case("Missing final byte", verify_digest, f.read_bytes()[:-1], value)
    print("DIGEST TESTS", counts, flush=True)


def mathematics():
    import numpy as np
    from proof import A, amin, amx, cats
    from engine import core
    from upper import witness
    from cpl_data import prepare
    from run_cover import cover
    from common import inputs
    import sky_certificate as sky

    inputs()
    for raw in ['{"x":1,"x":2}', '{"a":Infinity}', "[NaN]", "1e500", '{"x"']:
        reject_case("Invalid JSON", strict_json, raw)
    reject_case("Boolean for integer", assert_same, {"n": True}, {"n": 1})
    for fn in [amx, amin]:
        for val in [A("nan"), A("inf"), A("-inf")]:
            reject_case("Nonfinite extrema", fn, A(1), val)
    # An early diagonal test misses the later entry of magnitude 2 in the first row.
    X = np.array([[1, 2], [2, 3]], dtype=np.int64) * 2**32
    p = np.zeros(2, dtype=np.int32)
    L = np.zeros((2, 2), dtype=np.int32)
    assert core().positive(2, X, 32, p, L) == 0
    X[0, 0] = 3 * 2**32
    assert core().positive(2, X, 32, p, L) == 1
    counts["Full Gram row"] = 2
    for cat in cats:
        for L in (1, 2):
            rec = read("certificates/" + cat + str(L) + ".json")
            bad = deepcopy(rec["field"])
            bad["samples"][-1] = 1
            reject_case("Nonzero tail sample", witness, cat, bad)
            bad = deepcopy(rec["field"])
            bad["samples"][0] = -1
            reject_case("Negative coefficient", witness, cat, bad)
            bad = deepcopy(rec["field"])
            bad["params"][2] = 0.31
            reject_case("Mass outside the box", witness, cat, bad)
            bad = deepcopy(rec["field"])
            bad["floor"] = 0
            reject_case("Vanishing speed floor", witness, cat, bad)
            bad = deepcopy(rec)
            bad["primal"]["upper"] -= 1
            reject_case("Smaller upper endpoint", field_proof, cat, L, bad)
            if L == 2:
                bad = deepcopy(rec["field"])
                bad["cap"] = 1
                reject_case("False slope cap", witness, cat, bad)
        ex = read("certificates/" + cat + "-examples.json")["witnesses"]
        bad = deepcopy(ex["CPL"])
        bad["eq"][0] = 1.2
        reject_case("CPL outside the box", witness, cat, bad)
        bad = deepcopy(ex["switch"])
        bad["ends"][0].reverse()
        reject_case("Reversed kinetic interval", witness, cat, bad)
        # These tests supply malformed trees directly to the integer checker.
        path = Path("certificates/" + cat + "-CPL")
        tree = np.frombuffer(path.with_suffix(".i32").read_bytes(), dtype="<i4").astype(np.int32)
        target = read(path.with_suffix(".json"))["bound"]["target"]
        mats, *_ = prepare(cat, read("seeds/" + cat + "CPLfit.json"))
        for op in (3, 4, -1, 6):
            bad = tree.copy()
            bad[0] = op
            reject_case("Invalid root or missing branches", cover, mats, target, bad)
        reject_case("Missing leaf", cover, mats, target, tree[:-1])
        reject_case("Trailing leaf", cover, mats, target, np.append(tree, np.int32(3)))
        reject_case("Raised CPL target", cover, mats, target + 2**36, tree)
        # Advance to an actual tangent instruction. Operand words are not opcodes.
        i = next(j for j, v in enumerate(tree) if v == 5)
        bad = tree.copy()
        bad[i + 1] = 2**30
        reject_case("Invalid tangent coefficient", cover, mats, target, bad)
        bad = tree.copy()
        bad[i + 1 : i + 14] = np.int32(1500 * 65536)
        reject_case("Unproved tangent", cover, mats, target, bad)
        print("TREE AND WITNESS TESTS", cat, "passed.", flush=True)
    rec = read("certificates/BAO1.json")
    for field in ["lower", "jump_loss", "visits"]:
        bad = deepcopy(rec)
        bad["bound"][field] += 1
        reject_case("Changed lower proof", field_proof, "BAO", 1, bad)
    bad = deepcopy(rec)
    bad["polynomial"]["rows"][20][2] += 100000000000
    reject_case("Changed storage polynomial", field_proof, "BAO", 1, bad)
    bad = deepcopy(rec)
    bad["polynomial"]["rows"].pop()
    reject_case("Missing storage panel", field_proof, "BAO", 1, bad)
    bad = deepcopy(rec)
    bad["polynomial"]["R"] = 0
    reject_case("Invalid high-redshift support", field_proof, "BAO", 1, bad)
    for source in ("lite", "pr3"):
        ident = (source, "BAO", "kg1", False)
        name = sky.label(*ident)
        d = read(sky.DEST)["cases"][name]
        nu = d["nuisance"]
        r, _, fg, _ = sky.extract(ident)
        v = deepcopy(r)
        v["x"][7] = 1.2
        reject_case("Field gain outside range", sky.physical, v)
        v = deepcopy(r)
        v["spectrum"][0, 10] = np.nan
        reject_case("Invalid spectrum", sky.enclose, v, source, nu, fg)
        v = deepcopy(r)
        v["DM"][0] *= 1.02
        reject_case("Distance changed", assert_same, d["high"], sky.release_check(v, source, nu, fg))
        v = deepcopy(r)
        v["spectrum"][0, 1000:1100] *= 1.03
        reject_case("Temperature changed", assert_same, d["high"], sky.release_check(v, source, nu, fg))
        v = deepcopy(r)
        v["spectrum"][4, 2:] = 0.0
        reject_case("Lensing changed", assert_same, d["high"], sky.release_check(v, source, nu, fg))
        if source == "pr3":
            g = fg.copy()
            g[300] += 1.0e-4
            reject_case("Wrong foreground", sky.enclose, r, source, nu, g)
            u = nu.copy()
            u["A_pol"] = 1.2
            reject_case("Wrong fixed calibration", sky.instrument_prior, u)
            u = nu.copy()
            u["A_cib_217"] = 500
            reject_case("Foreground outside prior", sky.instrument_prior, u)
        else:
            reject_case("Wrong absolute calibration", sky.enclose, r, source, 0.7, None)
    print("MATHEMATICAL TESTS passed.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data")
    parser.add_argument("--vendor")
    options = parser.parse_args()
    configure(options.data, options.vendor)
    digests(manifest())
    mathematics()
    for k, v in counts.items():
        print(k, v)
    print("PASS", sum(counts.values()), "checks in", len(counts), "groups.", flush=True)


if __name__ == "__main__":
    main()
