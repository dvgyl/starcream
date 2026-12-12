"""Zero-dependency physical admitters for Arb-tightened DESI DR2 cosmology proofs.

1. `desi_dr2_high_h_arb`: Continuous all-13-DESI high-H0 exclusion (H0 >= 73, r_d >= 145 Mpc,
   omega_cb >= 0.137, all separately conserved flat GR rho + p >= 0 late-time components),
   using 2,048-panel composite Simpson integration with an explicit analytical 4th-derivative
   remainder in exact Fraction arithmetic (certifying chi^2 >= 39.7046271192).
2. `desi_dr2_canonical_joint`: Unrestricted canonical quintessence (V >= 0, -rho <= p <= rho)
   exact shape cuts over all 13 DESI distances plus the 3-coordinate early-CMB Gaussian
   (certifying chi^2 >= 0.8229713202 at both 0.060 and 0.100 eV).
"""

from __future__ import annotations

from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
from typing import Any

from ..schema import check, parse_bool_list, parse_int

DESI_HASHES = {
    "mean.txt": "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
    "cov.txt": "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
}
UNIT = 10**16
HIGH_DOMAIN = "flat-GR-high-H0-DESI-13"
EARLY_MEAN = ["0.0104103", "0.02223", "0.1192"]
EARLY_COV = [
    ["6.62099420e-12", "1.24442058e-10", "-1.31731741e-09"],
    ["1.24442058e-10", "2.13441666e-8", "-1.15345007e-7"],
    ["-1.31731741e-09", "-1.15345007e-7", "1.69776300e-6"],
]


def _exact_int(v: F) -> int:
    check(v == int(v), "Non-integral scaled data")
    return int(v)


def _raw_desi(data_dir: Path) -> tuple[list[tuple[F, F, str]], list[list[F]]]:
    for name, expected in DESI_HASHES.items():
        path = data_dir / name
        check(path.is_file(), f"Missing DESI input {path}")
        check(hashlib.sha256(path.read_bytes()).hexdigest() == expected, f"DESI hash mismatch on {name}")
    rows = [s.split() for s in (data_dir / "mean.txt").read_text().splitlines() if s and not s.startswith("#")]
    cov = [[F(x) for x in line.split()] for line in (data_dir / "cov.txt").read_text().splitlines() if line.strip()]
    check(len(rows) == 13 and len(cov) == 13, "Expected 13 DESI DR2 distance rows")
    return [(F(z), F(y), k) for z, y, k in rows], cov


def _sqrt_up(x: F, scale: int = 10**15) -> F:
    v = x * scale**2
    k = math.isqrt(v.numerator // v.denominator)
    return F(k + int(k * k < v), scale)


def _q_up(z: F) -> F:
    denom = F(".73") ** 2 + F(".137") * ((1 + z) ** 3 - 1)
    return _sqrt_up((F("2997.92458") / 145) ** 2 / denom)


def _dm_up(z: F) -> F:
    """Upper bound on int_0^z q_up(u) du via 2048-panel composite Simpson + analytical |q''''| remainder."""
    n = 2048
    h = z / n
    weighted = _q_up(F(0)) + _q_up(z)
    weighted += sum((4 if i % 2 else 2) * _q_up(i * h) for i in range(1, n))
    k = F("2997.92458") / 145
    w = F(".137")
    a = F(".73") ** 2
    b, c, e = 3 * w * (1 + z) ** 2, 6 * w * (1 + z), 6 * w
    m4 = k / F(".73") * (
        F(105, 16) * b**4 / a**4
        + F(45, 4) * b * b * c / a**3
        + F(9, 4) * c * c / a**2
        + 3 * b * e / a**2
    )
    return h * weighted / 3 + z * h**4 * m4 / 180


def _shape_rows(rows: list[tuple[F, F, str]]) -> list[list[int]]:
    n = 16
    lookup = {(z, k[:2]): i for i, (z, _, k) in enumerate(rows)}
    zvals = sorted({z for z, _, _ in rows})
    z0 = zvals[0]
    ratio = (1 + z0) ** 3 * (1 - (1 + z0) ** -2) / (2 * z0)
    s = F(1)
    while s**3 < ratio:
        s += F(1, 10000)

    def row_of(terms: list[tuple[int, F]]) -> list[int]:
        row = [F(0)] * n
        for index, coeff in terms:
            row[index] += coeff
        den = math.lcm(*(v.denominator for v in row))
        values = [int(v * den) for v in row]
        gcd = math.gcd(*values)
        return [v // gcd for v in values]

    result: list[list[int]] = []
    extra = {(F(".510"), F(".706")): F(".57275"), (F("1.321"), F("1.484")): F("1.41551")}
    for ia, a in enumerate(zvals):
        for b in zvals[ia + 1 :]:
            splits = [a + (b - a) * j / 16 for j in range(17)]
            if (a, b) in extra:
                splits.append(extra[(a, b)])
            for t in splits:
                for upper in (True, False):
                    if upper:
                        h1 = -(t - a)
                        h2 = -(1 + b) ** 3 * ((1 + t) ** -2 - (1 + b) ** -2) / 2
                        terms = [(a, "DM", F(-1)), (b, "DM", F(1)), (a, "DH", h1), (b, "DH", h2)]
                    else:
                        h1 = (1 + a) ** 3 * ((1 + a) ** -2 - (1 + t) ** -2) / 2
                        terms = [(a, "DM", F(1)), (b, "DM", F(-1)), (a, "DH", h1), (b, "DH", b - t)]
                    coeffs: list[tuple[int, F]] = []
                    for z, kind, val in terms:
                        if z != z0:
                            coeffs.append((lookup[z, kind], val))
                        elif kind == "DM":
                            coeffs.append((lookup[z, "DV"], val * (1 if val >= 0 else s)))
                        else:
                            coeffs.append((lookup[z, "DV"], val * (1 / s**2 if val >= 0 else 1) / z))
                    result.append(row_of(coeffs))
    return result


def admit_desi_dr2_high_h_arb(p: dict[str, Any], data_dir: Path) -> None:
    """Admit the Arb-tightened continuous all-13-DESI high-H0 upper-envelope model."""
    rows, cov = _raw_desi(data_dir)
    unit = parse_int(p.get("data_unit_denominator"))
    check(unit == UNIT and unit > 0, "Unexpected data_unit_denominator for Arb high-H0 model")
    check(p.get("domain") == HIGH_DOMAIN, f"Expected domain {HIGH_DOMAIN!r}")
    d = [y for _, y, _ in rows]
    n = len(d)
    ident = [[str(int(i == j)) for j in range(n)] for i in range(n)]
    check(parse_bool_list(p.get("nonnegative"), n) == [False] * n, "High-H0 model requires nonnegative == [False]*13")
    expected = {
        "kind": "lifted-linear-v1",
        "domain": HIGH_DOMAIN,
        "conditions": [
            "H0 >= 73 km/s/Mpc",
            "r_d >= 145 Mpc",
            "omega_cb >= 0.137",
            "Flat expanding GR. Conserved cold matter. Other conserved components satisfy rho+p >= 0.",
        ],
        "inputs": DESI_HASHES,
        "A": ident,
        "B": ident,
        "v": ["0"] * n,
        "d": [str(_exact_int(x * UNIT)) for x in d],
        "C": [[str(_exact_int(x * UNIT**2)) for x in r] for r in cov],
        "nonnegative": [False] * n,
        "epsilon": "0",
        "data_unit_denominator": str(UNIT),
        "error_set": "ellipsoid",
    }
    caps = p.get("g")
    check(isinstance(caps, list) and len(caps) == n, "Invalid g vector length")
    for (z, _, kind), cap_str in zip(rows, caps):
        cap = F(parse_int(cap_str), UNIT)
        if kind == "DH_over_rs":
            ok = cap >= _q_up(z)
        elif kind == "DM_over_rs":
            ok = cap >= _dm_up(z)
        elif kind == "DV_over_rs":
            ok = cap**3 >= z * _dm_up(z) ** 2 * _q_up(z)
        else:
            raise ValueError(f"Unknown DESI observable {kind}")
        check(ok, f"Arb/Simpson upper bound failed at z={z} ({kind})")
    expected["g"] = caps
    check(json.dumps(p, sort_keys=True) == json.dumps(expected, sort_keys=True), "Arb high-H0 model structure mismatch")


def admit_desi_dr2_canonical_joint(p: dict[str, Any], data_dir: Path) -> None:
    """Admit the exact 16-coordinate DESI-13 + early-CMB canonical shape-cut model."""
    rows, cov = _raw_desi(data_dir)
    unit = parse_int(p.get("data_unit_denominator"))
    check(unit == UNIT and unit > 0, "Unexpected data_unit_denominator for canonical joint model")
    domain = p.get("domain")
    check(domain in ("canonical-0.060", "canonical-0.100"), f"Unexpected canonical domain: {domain!r}")
    assert isinstance(domain, str)
    d = [y for _, y, _ in rows] + [F(x) for x in EARLY_MEAN]
    cov_full = [r + [F(0)] * 3 for r in cov] + [[F(0)] * 13 + [F(x) for x in r] for r in EARLY_COV]
    n = len(d)
    ident = [[str(int(i == j)) for j in range(n)] for i in range(n)]
    check(parse_bool_list(p.get("nonnegative"), n) == [False] * n, "Canonical joint model requires nonnegative == [False]*16")
    candidates = _shape_rows(rows)
    active = p.get("active_cuts")
    check(
        isinstance(active, list) and len(active) > 0 and all(type(i) is int and 0 <= i < len(candidates) for i in active),
        "Invalid active_cuts indices",
    )
    expected = {
        "kind": "lifted-linear-v1",
        "domain": domain,
        "conditions": [
            "Flat expanding GR. Standard matter and radiation. A canonical scalar has V >= 0.",
            "Gaussian early-CMB term as specified in verify.py.",
            "Neutrino mass sum in eV " + domain.split("-")[1],
        ],
        "inputs": DESI_HASHES,
        "A": ident,
        "B": [[str(x) for x in candidates[i]] for i in active],
        "g": ["0"] * len(active),
        "active_cuts": active,
        "v": ["0"] * n,
        "d": [str(_exact_int(x * UNIT)) for x in d],
        "C": [[str(_exact_int(x * UNIT**2)) for x in r] for r in cov_full],
        "nonnegative": [False] * n,
        "epsilon": "0",
        "data_unit_denominator": str(UNIT),
        "error_set": "ellipsoid",
    }
    check(json.dumps(p, sort_keys=True) == json.dumps(expected, sort_keys=True), "Canonical joint model mismatch")
