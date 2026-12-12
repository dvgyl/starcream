"""Zero-dependency physical admitter for the model-independent DESI DR2 + Pantheon+SH0ES
inverse-distance-ladder bounds (Attack 1 — Hubble Tension).

Rebuilds exact rational dual lower bounds directly from SHA-256-verified raw DESI DR2
(`mean.txt`, `cov.txt`) and Pantheon+SH0ES (`pantheon_plus.dat`, `pantheon_plus_cov.txt`)
files using pure-Python stdlib arithmetic (no smoothness assumptions on H(z) > 0 for the
order branches `sn`, `free`, `fixed`, and exact K-Lipschitz support for `K0p5`, `K2p0`).
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
from typing import Any

from ..schema import check

LADDER_RAW_SHA256 = {
    "mean.txt": "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
    "cov.txt": "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
    "pantheon_plus.dat": "1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8",
    "pantheon_plus_cov.txt": "abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc",
}

UNIT = 10**6
GRID = 10**38
ORDER = ("sn", "free", "fixed")
SLOPES = ("K0p5", "K1p0", "K2p0", "K5p0", "K10p0", "K25p0", "K100p0")
DEFAULT_WEIGHTS_DIR = Path(__file__).resolve().parents[2] / "certificates" / "hubble_ladder"


def _digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _ceil_div(a: int, b: int) -> int:
    return -((-a) // b)


def _log_reduced(x: F) -> tuple[F, F]:
    check(1 <= x <= 2, "Logarithm reduction failed.")
    t = (x - 1) / (x + 1)
    p = t.numerator * GRID // t.denominator
    q = _ceil_div(t.numerator * GRID, t.denominator)
    lo, hi = p, q
    total_lo = total_hi = 0
    for k in range(46):
        total_lo += 2 * lo // (2 * k + 1)
        total_hi += _ceil_div(2 * hi, 2 * k + 1)
        lo = lo * p * p // GRID**2
        hi = _ceil_div(hi * q * q, GRID**2)
    return F(total_lo, GRID), F(total_hi + _ceil_div(18 * hi, 8 * 93), GRID)


def _add(a: tuple[F, F], b: tuple[F, F]) -> tuple[F, F]:
    return (a[0] + b[0], a[1] + b[1])


def _scale(a: tuple[F, F], s: F | int) -> tuple[F, F]:
    return (a[0] * s, a[1] * s) if s >= 0 else (a[1] * s, a[0] * s)


def _mul(a: tuple[F, F], b: tuple[F, F]) -> tuple[F, F]:
    t = [v * w for v in a for w in b]
    return min(t), max(t)


def _square(a: tuple[F, F]) -> tuple[F, F]:
    return (0 if a[0] <= 0 <= a[1] else min(v * v for v in a), max(v * v for v in a))


@lru_cache(maxsize=4096)
def _ln(x: F) -> tuple[F, F]:
    check(x > 0, "Logarithm requires a positive argument.")
    k = x.numerator.bit_length() - x.denominator.bit_length()
    v = x / F(2) ** k
    if v < 1:
        k -= 1
        v *= 2
    return _add(_log_reduced(v), _scale(_LOG2, k))


_LOG2 = _log_reduced(F(2))
_LN10 = _ln(F(10))
_MAG = (5 / _LN10[1], 5 / _LN10[0])


def _mag(x: F) -> tuple[F, F]:
    return _mul(_MAG, _ln(F(x)))


def _root(x: F) -> tuple[F, F]:
    n = math.isqrt(x.numerator * GRID**2 // x.denominator)
    return F(n, GRID), F(n + 1, GRID)


@lru_cache(maxsize=16000)
def _exp_minus(x: F) -> tuple[F, F]:
    check(x >= 0, "Expected a nonnegative exponential argument.")
    k = 0
    while x > F(1, 2):
        x /= 2
        k += 1
    term = total = F(1)
    for j in range(1, 36):
        term *= -x / j
        total += term
    lo = math.floor(GRID * total)
    hi = math.ceil(GRID * (total - term * x / 36))
    for _ in range(k):
        lo = lo * lo // GRID
        hi = _ceil_div(hi * hi, GRID)
    return F(lo, GRID), F(hi, GRID)


def _slope_support(totals: dict[F, int], K: F, den: int) -> F:
    amount = sum(totals.values())
    check(amount >= 0, "The H0 constraint has the wrong sign.")
    value = F(amount, den) * (25 + _mag(F("299792.458") / 73)[1])
    prev = F()
    suffix = amount
    for z, wi in sorted(totals.items()):
        a, b = _exp_minus(K * z)
        flo, fhi = (1 - b) / K, (1 - a) / K
        fmag = (_mag(flo)[0], _mag(fhi)[1])
        value += _scale(fmag, F(wi, den))[1]
        value += F(max(0, suffix), den) * _MAG[1] * K * (z - prev)
        prev = z
        suffix -= wi
    return value


def _table(data_dir: Path) -> list[tuple[int, F, F, F, F]]:
    with (data_dir / "pantheon_plus.dat").open() as f:
        fields = f.readline().split()
        indices = [fields.index(s) for s in ["IS_CALIBRATOR", "zHD", "zHEL", "m_b_corr", "CEPH_DIST"]]
        out = []
        for line in f:
            p = line.split()
            cal, z, hel, m, cep = [F(p[i]) for i in indices]
            out.append((int(cal), z, hel, m, cep))
    return out


def _cov_integer(s: str) -> int:
    a, period, b = s.strip().partition(".")
    check(period == "." and len(b) <= 8 and b.isdigit(), "Covariance precision changed.")
    return (-1 if a.startswith("-") else 1) * (abs(int(a)) * 10**8 + int(b.ljust(8, "0")))


def _variances(data_dir: Path, raw: list[Any], selection: list[bool], vectors: list[list[int]]) -> list[int]:
    full = []
    for ws in vectors:
        perm = iter(ws)
        full.append([next(perm) if use else 0 for use in selection])
    totals = [0] * len(full)
    with (data_dir / "pantheon_plus_cov.txt").open() as f:
        n = int(f.readline())
        check(n == len(raw), "Unexpected covariance size.")
        for i in range(n):
            row = [_cov_integer(f.readline()) for _ in range(n)]
            for j, w in enumerate(full):
                if w[i]:
                    totals[j] += w[i] * sum(a * b for a, b in zip(row, w))
        check(not f.read().strip(), "Extra covariance entries.")
    return totals


def _bao(data_dir: Path) -> list[tuple[F, F, F]]:
    raw = [r.split() for r in (data_dir / "mean.txt").read_text().splitlines() if r and r[0] != "#"]
    cc = [[F(x) for x in r.split()] for r in (data_dir / "cov.txt").read_text().splitlines() if r and r[0] != "#"]
    check(all(cc[i][j] == cc[j][i] for i in range(len(cc)) for j in range(len(cc))), "Asymmetric BAO covariance.")
    schur = [r.copy() for r in cc]
    for i in range(len(cc)):
        check(schur[i][i] > 0, "BAO covariance is not positive definite.")
        for j in range(i + 1, len(cc)):
            for k in range(i + 1, len(cc)):
                schur[j][k] -= schur[j][i] * schur[i][k] / schur[i][i]
    idx = [i for i, v in enumerate(raw) if v[2] == "DM_over_rs"]
    for i in idx:
        for j in idx:
            if i != j:
                check(cc[i][j] == 0, "Transverse covariance is not diagonal.")
    return [(F(raw[i][0]), F(raw[i][1]), cc[i][i]) for i in idx]


def _scalar_lower(y: F, v: F, u: F) -> F:
    if not u:
        return F(0)
    disc = _add((y * y, y * y), _scale(_MAG, -4 * u * v))
    check(disc[0] > 0, "The quadratic root is outside this certificate branch.")
    lo = (y + _root(disc[0])[0]) / 2
    hi = (y + _root(disc[1])[1]) / 2
    sq = _square((lo - y, hi - y))[0] / v
    m = (_mag(145 * lo)[0] + 25, _mag(145 * hi)[1] + 25)
    return sq + _scale(m, 2 * u)[0]


def _resolve_weights_dir(data_dir: Path) -> Path:
    if (data_dir / "dual_weights.json").is_file() and (data_dir / "slope_weights.json").is_file():
        return data_dir
    check(
        (DEFAULT_WEIGHTS_DIR / "dual_weights.json").is_file()
        and (DEFAULT_WEIGHTS_DIR / "slope_weights.json").is_file(),
        f"Missing dual_weights.json / slope_weights.json in {data_dir} or {DEFAULT_WEIGHTS_DIR}",
    )
    return DEFAULT_WEIGHTS_DIR


@lru_cache(maxsize=4)
def _rebuild_cached(
    data_dir_str: str,
    weights_dir_str: str,
    dual_sha: str,
    slope_sha: str,
) -> dict[str, dict[str, Any]]:
    data_dir = Path(data_dir_str)
    weights_dir = Path(weights_dir_str)
    raw = _table(data_dir)
    select = [bool(c or z > F(".01")) for c, z, _, _, _ in raw]
    sn = [r for r, use in zip(raw, select) if use]
    data = _bao(data_dir)
    dual_w = json.loads((weights_dir / "dual_weights.json").read_text())
    slope_w = json.loads((weights_dir / "slope_weights.json").read_text())
    names = ORDER + SLOPES
    weights = {k: (slope_w[k] if k in SLOPES else dual_w[k]) for k in names}
    ww = [weights[k]["sn"] for k in names]
    for k in names:
        w = weights[k]
        check(
            type(w["denominator"]) is int
            and w["denominator"] > 0
            and len(w["sn"]) == len(sn)
            and len(w["bao"]) == (0 if k == "sn" else len(data))
            and all(type(x) is int for x in w["sn"] + w["bao"]),
            "Invalid projection weights.",
        )
    var = _variances(data_dir, raw, select, ww)
    models: dict[str, dict[str, Any]] = {}
    bounds: dict[str, F] = {}
    for i, key in enumerate(names):
        w = weights[key]
        den = w["denominator"]
        ws = w["sn"]
        wb = w["bao"]
        totals: dict[F, int] = defaultdict(int)
        sumcal = 0
        yy = F(0)
        for wi, (c, z, hel, m, cep) in zip(ws, sn):
            if c:
                sumcal += wi
                yy += wi * (m - cep)
            else:
                totals[z] += wi
                yy += wi * m + _scale(_mag(1 + hel), -wi)[0]
        for wi, (z, y, v) in zip(wb, data):
            totals[z] += wi
        if key in SLOPES:
            check(sum(ws) == 0 and sum(wb) >= 0, "Calibration or ruler condition failed.")
            support = _slope_support(totals, F(key[1:].replace("p", ".")), den)
        else:
            check(sumcal == sum(wb), "Calibration nuisance does not cancel.")
            check(sum(wb) >= 0 if key == "fixed" else sum(wb) == 0, "Sound-horizon sign failed.")
            cumulative = 0
            for z in sorted(totals):
                cumulative += totals[z]
                check(cumulative >= 0, "Distance ordering failed.")
            check(cumulative == 0, "Distance intercept does not cancel.")
            support = F()
        a = 2 * yy / den - F(var[i], den**2 * 10**8)
        b = sum((_scalar_lower(y, v, F(wi, den)) for wi, (_, y, v) in zip(wb, data)), F())
        ia, ib = math.floor(a * UNIT), math.floor((b - 2 * support) * UNIT)
        bound = F(ia + ib, UNIT)
        if wb:
            gate = bounds["sn"] + min(y * y / (4 * v) for _, y, v in data)
            check(gate >= bound, "The exterior branch fails.")
        bounds[key] = bound
        models[key] = {
            "kind": "lifted-linear-v1",
            "domain": "flat-distance-order-" + key,
            "input_sha256": LADDER_RAW_SHA256,
            "weight_sha256": slope_sha if key in SLOPES else dual_sha,
            "chi2_unit_denominator": str(UNIT),
            "A": [["1", "0", "0", "-1"]],
            "d": ["0"],
            "radii": ["0"],
            "epsilon": "0",
            "error_set": "box",
            "v": ["0", "1", "0", "1"],
            "B": [["-1", "0", "-1", "0"], ["0", "-1", "1", "0"]],
            "g": [str(-ia), str(-ib)],
            "nonnegative": [False] * 4,
        }
    return models


def admit_desi_pantheon_ladder(model: dict[str, Any], data_dir: Path) -> None:
    """Physically admit a DESI DR2 + Pantheon+SH0ES model-independent distance-ladder model."""
    for name, expected in LADDER_RAW_SHA256.items():
        path = data_dir / name
        check(path.is_file(), f"Missing raw cosmology input {name} in {data_dir}")
        check(_digest(path) == expected, f"Raw input SHA-256 mismatch: {name}")
    domain = model.get("domain")
    check(isinstance(domain, str) and domain.startswith("flat-distance-order-"), "Bad distance-ladder domain")
    key = domain.removeprefix("flat-distance-order-")
    check(key in ORDER or key in SLOPES, f"Unknown distance-ladder branch: {key!r}")
    weights_dir = _resolve_weights_dir(data_dir)
    dual_sha = _digest(weights_dir / "dual_weights.json")
    slope_sha = _digest(weights_dir / "slope_weights.json")
    expected_model = _rebuild_cached(str(data_dir.resolve()), str(weights_dir.resolve()), dual_sha, slope_sha)[key]
    check(
        json.dumps(model, sort_keys=True, separators=(",", ":"))
        == json.dumps(expected_model, sort_keys=True, separators=(",", ":")),
        f"Distance-ladder physical model replay mismatch for branch {key!r}",
    )
