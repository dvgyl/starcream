"""Opus-hardened zero-dependency exact-rational verifier for Starcream's admitted DESI DR2 proofs.

Implements all four hardening rules from the Dec 10 audit:
1. Strict canonical base-10 integer string and JSON boolean validation (rejects floats,
   underscores, and truthy strings like "false").
2. Exact symmetry and rational LDL positive-definiteness check on C inside verify().
3. Independent physical admission for every released model directly from raw
   ../../datasets/cosmology/{mean.txt,cov.txt}, including explicit nonnegative
   and positive data_unit_denominator checks.
4. Built-in negative test suite confirming malformed inputs are rejected.
"""
import copy
import hashlib
import json
import math
import re
from fractions import Fraction as F
from functools import reduce
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT.parent.parent / "datasets" / "cosmology"
INT_RE = re.compile(r"(?:0|-?[1-9][0-9]{0,1023})")


def check(ok, msg="Certificate failed"):
    if not ok:
        raise ValueError(msg)


def parse_int(val):
    check(type(val) is str and INT_RE.fullmatch(val) is not None, f"Invalid canonical integer: {val!r}")
    return int(val)


def parse_bool_list(vals, n):
    check(isinstance(vals, list) and len(vals) == n, "Invalid nonnegative list length")
    check(all(type(b) is bool for b in vals), "nonnegative entries must be strict JSON booleans")
    return vals


def parse_vec(vals, n):
    check(isinstance(vals, list) and len(vals) == n, "Vector dimension mismatch")
    return [parse_int(x) for x in vals]


def parse_mat(mat, r, c):
    check(isinstance(mat, list) and len(mat) == r, "Matrix row dimension mismatch")
    return [parse_vec(row, c) for row in mat]


def dot(a, b):
    check(len(a) == len(b), "Dot product dimension mismatch")
    return sum(x * y for x, y in zip(a, b))


def check_symmetric_pd(C):
    n = len(C)
    check(n > 0 and all(len(row) == n for row in C), "Covariance matrix must be square")
    for i in range(n):
        for j in range(i + 1, n):
            check(C[i][j] == C[j][i], "Covariance matrix is not symmetric")
    M = [[F(v) for v in row] for row in C]
    for k in range(n):
        pivot = M[k][k]
        check(pivot > 0, f"Covariance matrix is not positive definite at pivot {k}")
        for i in range(k + 1, n):
            factor = M[i][k] / pivot
            for j in range(k + 1, n):
                M[i][j] -= factor * M[k][j]


def verify(p, c):
    check(type(c) is dict and type(p) is dict, "Payload must be JSON object")
    check(c.get("schema") == "StarcreamCertificate/v1", "Bad certificate schema")
    check(p.get("kind") == "lifted-linear-v1", "Bad model kind")

    v = parse_vec(p["v"], len(p["v"]))
    d = parse_vec(p["d"], len(p["d"]))
    g = parse_vec(p["g"], len(p["g"]))
    n, m, k = len(v), len(d), len(g)
    A = parse_mat(p["A"], m, n)
    B = parse_mat(p["B"], k, n)
    eps = parse_int(p["epsilon"])
    pos = parse_bool_list(p["nonnegative"], n)
    check(eps >= 0, "Negative epsilon")

    kind = c.get("kind")
    if kind == "feasible":
        check(p.get("primal_exact") is True and p.get("error_set") == "box", "Infeasible model type")
        den = parse_int(c["x_denominator"])
        check(den > 0, "Non-positive denominator")
        x_int = parse_vec(c["x"], n)
        check(all((not b) or xi >= 0 for b, xi in zip(pos, x_int)), "Primal sign violation")
        check(all(dot(row, x_int) <= gi * den for row, gi in zip(B, g)), "Primal B*x <= g violation")
        radii = parse_vec(p["radii"], m)
        check(all(r >= 0 for r in radii), "Negative radius")
        check(
            all(abs(dot(a_row, x_int) - di * den) + eps * den <= ri * den for a_row, di, ri in zip(A, d, radii)),
            "Primal data-box violation",
        )
        return True

    check(kind in ("distance", "lower"), f"Unknown certificate kind: {kind!r}")
    w = parse_vec(c["w"], m)
    lam = parse_vec(c["multipliers"], k)
    num, den = parse_vec(c["claim"], 2)
    check(den > 0 and all(li >= 0 for li in lam), "Invalid claim denominator or negative multiplier")

    for j in range(n):
        slack = v[j] + dot(lam, [row[j] for row in B]) - dot(w, [row[j] for row in A])
        check(slack >= 0 if pos[j] else slack == 0, f"Dual cone violation at column {j}")

    margin = dot(w, d) - dot(lam, g) - eps * sum(abs(wi) for wi in w)
    if kind == "distance":
        check(p.get("error_set") == "ellipsoid" and all(vi == 0 for vi in v), "Distance cert requires ellipsoid & v=0")
        C = parse_mat(p["C"], m, m)
        check_symmetric_pd(C)
        variance = dot(w, [dot(row, w) for row in C])
        check(variance > 0 and margin > 0 and num >= 0 and margin * margin * den >= num * variance, "Distance bound failed")
    else:
        check(p.get("error_set") == "box", "Lower cert requires box error_set")
        radii = parse_vec(p["radii"], m)
        check(all(r >= 0 for r in radii), "Negative radius")
        check((margin - dot([abs(wi) for wi in w], radii)) * den >= num, "Lower bound failed")
    return True


def load_raw_desi():
    rows = [s.split() for s in (DATA / "mean.txt").read_text().splitlines() if s and not s.startswith("#")]
    cov = [[F(x) for x in r.split()] for r in (DATA / "cov.txt").read_text().splitlines()]
    check(len(rows) == 13 and len(cov) == 13, "Expected 13 DESI DR2 distance rows")
    return rows, cov


def admit_shape(p):
    rows, cov = load_raw_desi()
    unit = parse_int(p["data_unit_denominator"])
    check(unit > 0, "data_unit_denominator must be positive")
    n = len(rows)
    check([F(parse_int(x), unit) for x in p["d"]] == [F(r[1]) for r in rows], "d mismatch vs mean.txt")
    check([[F(parse_int(x), unit * unit) for x in r] for r in p["C"]] == cov, "C mismatch vs cov.txt")
    ident = [[str(int(i == j)) for j in range(n)] for i in range(n)]
    check(p["A"] == ident and p["g"] == ["0", "0"] and p["v"] == ["0"] * n and p["epsilon"] == "0", "Bad shape model structure")
    check(parse_bool_list(p["nonnegative"], n) == [False] * n, "Shape model must have nonnegative == [False]*13")

    idx = {(F(z), k[:2]): i for i, (z, _, k) in enumerate(rows)}
    proven = []
    for a, b, t, upper in [(F("1.321"), F("1.484"), F("1.422875"), True), (F(".510"), F(".706"), F(".5835"), False)]:
        row = [F(0)] * n
        sign = 1 if upper else -1
        row[idx[b, "DM"]] = sign
        row[idx[a, "DM"]] = -sign
        if upper:
            row[idx[a, "DH"]] = a - t
            row[idx[b, "DH"]] = -(1 + b) ** 3 * ((1 + t) ** -2 - (1 + b) ** -2) / 2
        else:
            row[idx[a, "DH"]] = (1 + a) ** 3 * ((1 + a) ** -2 - (1 + t) ** -2) / 2
            row[idx[b, "DH"]] = b - t
        mul = math.lcm(*(e.denominator for e in row))
        ints = [int(mul * e) for e in row]
        gcd = reduce(math.gcd, ints)
        proven.append([str(x // gcd) for x in ints])
    check(proven == p["B"], "Shape model B inequalities do not match exact admission")


def admit_high_h(p):
    rows, cov = load_raw_desi()
    unit = parse_int(p["data_unit_denominator"])
    check(unit > 0, "data_unit_denominator must be positive")
    n = len(rows)
    check([F(parse_int(x), unit) for x in p["d"]] == [F(r[1]) for r in rows], "d mismatch vs mean.txt")
    check([[F(parse_int(x), unit * unit) for x in r] for r in p["C"]] == cov, "C mismatch vs cov.txt")
    ident = [[str(int(i == j)) for j in range(n)] for i in range(n)]
    check(p["A"] == ident and p["B"] == ident and p["epsilon"] == "0" and p["v"] == ["0"] * n, "Bad high-H0 model structure")
    check(parse_bool_list(p["nonnegative"], n) == [False] * n, "High-H0 model must have nonnegative == [False]*13")

    scale = 10**14

    def q_upper(z):
        square = (F("2997.92458") / 145) ** 2 / (F(".73") ** 2 + F(".137") * ((1 + z) ** 3 - 1))
        square *= scale**2
        floor = math.isqrt(square.numerator // square.denominator)
        return F(floor + (floor**2 < square), scale)

    for (zs, _, kind), bound in zip(rows, p["g"]):
        z = F(zs)
        upper = F(parse_int(bound), unit)
        h = q_upper(z)
        if kind == "DH_over_rs":
            check(upper >= h, f"DH upper bound too tight at z={z}")
            continue
        dz = z / 768
        m_val = dz * sum(q_upper(j * dz) for j in range(768))
        if kind == "DM_over_rs":
            check(upper >= m_val, f"DM upper bound too tight at z={z}")
        else:
            check(upper**3 >= z * m_val * m_val * h, f"DV upper bound too tight at z={z}")


def run_negative_tests(p_good, c_good):
    c_float = copy.deepcopy(c_good)
    c_float["claim"] = [39.9, "1"]
    for label, p_t, c_t in [
        ("float_claim", p_good, c_float),
        ("underscore_int", p_good, {**c_good, "claim": ["1_000", "1"]}),
        ("trailing_newline", p_good, {**c_good, "claim": ["5\n", "1"]}),
        ("negative_zero", p_good, {**c_good, "claim": ["-0", "1"]}),
        ("string_bool", {**p_good, "nonnegative": ["false"] * 13}, c_good),
        ("asymmetric_C", {**p_good, "C": [[str(int(v) + (1 if (i == 0 and j == 1) else 0)) for j, v in enumerate(row)] for i, row in enumerate(p_good["C"])]}, c_good),
        ("non_pd_C", {**p_good, "C": [["0"] * 13 for _ in range(13)]}, c_good),
    ]:
        try:
            verify(p_t, c_t)
        except ValueError:
            continue
        raise AssertionError(f"Negative test {label} unexpectedly passed!")

    # 8. Negative data_unit_denominator with flipped signs must fail physical admission
    p_neg_unit = copy.deepcopy(p_good)
    p_neg_unit["data_unit_denominator"] = str(-int(p_good["data_unit_denominator"]))
    p_neg_unit["d"] = [str(-int(x)) for x in p_good["d"]]
    p_neg_unit["g"] = [str(-int(x)) for x in p_good["g"]]
    try:
        admit_high_h(p_neg_unit)
    except ValueError:
        return
    raise AssertionError("Negative test negative_unit unexpectedly passed!")


def main():
    admitted = [
        ("model.json", "certificate.json", admit_shape),
        ("high_h_model.json", "high_h_certificate.json", admit_high_h),
    ]
    for m_name, c_name, admit_fn in admitted:
        raw = (ROOT / m_name).read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        p = json.loads(raw)
        c = json.loads((ROOT / c_name).read_text())
        check(c["model_sha256"] == digest, f"Digest mismatch on {c_name}")
        admit_fn(p)
        verify(p, c)
        val = F(int(c["claim"][0]), int(c["claim"][1]))
        print(f"{c_name}: ADMITTED & VERIFIED (chi2 >= {float(val):.8f}, sha256={digest[:12]}...)")
        if m_name == "high_h_model.json":
            run_negative_tests(p, c)
            print("hardening_negative_tests: ALL 8 MALFORMED INPUTS REJECTED")


if __name__ == "__main__":
    main()
