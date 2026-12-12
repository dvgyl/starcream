"""Pluggable physical admission registry for StarcreamCertificate/v1 models.

Every released scientific model MUST be independently rebuilt from hashed raw public
data via an admitter before being reported as PHYSICALLY_ADMITTED.
"""

from __future__ import annotations

from fractions import Fraction as F
from functools import reduce
import hashlib
import math
from pathlib import Path
from typing import Any, Callable

from .schema import VerificationError, check, parse_bool_list, parse_int

DESI_RAW_SHA256 = {
    "mean.txt": "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
    "cov.txt": "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
}

AdmitterFn = Callable[[dict[str, Any], Path], None]
ADMITTERS: dict[str, AdmitterFn] = {}


def register_admitter(name: str) -> Callable[[AdmitterFn], AdmitterFn]:
    def deco(fn: AdmitterFn) -> AdmitterFn:
        ADMITTERS[name] = fn
        return fn

    return deco


def list_admitters() -> list[str]:
    return sorted(ADMITTERS.keys())


def admit_model(name: str, model: dict[str, Any], data_dir: str | Path) -> None:
    check(name in ADMITTERS, f"Unknown physical admitter: {name!r} (available: {list_admitters()})")
    ADMITTERS[name](model, Path(data_dir))


def _load_raw_desi(data_dir: Path) -> tuple[list[list[str]], list[list[F]]]:
    mean_path = data_dir / "mean.txt"
    cov_path = data_dir / "cov.txt"
    check(mean_path.is_file() and cov_path.is_file(), f"Missing DESI DR2 mean.txt/cov.txt in {data_dir}")
    check(hashlib.sha256(mean_path.read_bytes()).hexdigest() == DESI_RAW_SHA256["mean.txt"], "DESI mean.txt SHA-256 mismatch")
    check(hashlib.sha256(cov_path.read_bytes()).hexdigest() == DESI_RAW_SHA256["cov.txt"], "DESI cov.txt SHA-256 mismatch")
    rows = [s.split() for s in mean_path.read_text().splitlines() if s and not s.startswith("#")]
    cov = [[F(x) for x in r.split()] for r in cov_path.read_text().splitlines() if r.strip()]
    check(len(rows) == 13 and len(cov) == 13, "Expected 13 DESI DR2 distance rows and 13x13 covariance")
    return rows, cov


def _check_desi_ellipsoid_envelope(p: dict[str, Any], allowed_extra: set[str]) -> None:
    check(p.get("kind") == "lifted-linear-v1", "Bad model kind")
    check(p.get("error_set") == "ellipsoid", "DESI distance model must use error_set == 'ellipsoid'")
    check("radii" not in p and "primal_exact" not in p, "Ellipsoid DESI model must not include box radii or primal_exact")
    required = {"kind", "error_set", "A", "B", "C", "d", "g", "v", "epsilon", "nonnegative", "data_unit_denominator"}
    check(required <= set(p.keys()), f"Missing required DESI model keys: {required - set(p.keys())}")
    check(set(p.keys()) <= (required | allowed_extra), f"Unexpected DESI model keys: {set(p.keys()) - (required | allowed_extra)}")


@register_admitter("desi_dr2_shape")
def admit_desi_dr2_shape(p: dict[str, Any], data_dir: Path) -> None:
    """Independently admit the unconditional non-phantom DESI DR2 distance-shape model."""
    _check_desi_ellipsoid_envelope(p, {"domain", "derivation", "inputs", "conditions"})
    rows, cov = _load_raw_desi(data_dir)
    unit = parse_int(p.get("data_unit_denominator"))
    check(unit > 0, "data_unit_denominator must be positive")
    n = len(rows)
    check([F(parse_int(x), unit) for x in p["d"]] == [F(r[1]) for r in rows], "d mismatch vs mean.txt")
    check([[F(parse_int(x), unit * unit) for x in r] for r in p["C"]] == cov, "C mismatch vs cov.txt")
    ident = [[str(int(i == j)) for j in range(n)] for i in range(n)]
    check(
        p["A"] == ident and p["g"] == ["0", "0"] and p["v"] == ["0"] * n and p["epsilon"] == "0",
        "Bad DESI shape model structure",
    )
    check(parse_bool_list(p["nonnegative"], n) == [False] * n, "Shape model requires nonnegative == [False]*13")

    idx = {(F(z), k[:2]): i for i, (z, _, k) in enumerate(rows)}
    proven: list[list[str]] = []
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


@register_admitter("desi_dr2_high_h")
def admit_desi_dr2_high_h(p: dict[str, Any], data_dir: Path) -> None:
    """Independently admit the continuous all-13-DESI high-H0 (rho + p >= 0) upper-envelope model."""
    _check_desi_ellipsoid_envelope(p, {"domain", "conditions", "inputs", "quadrature_panels"})
    rows, cov = _load_raw_desi(data_dir)
    unit = parse_int(p.get("data_unit_denominator"))
    check(unit > 0, "data_unit_denominator must be positive")
    n = len(rows)
    check([F(parse_int(x), unit) for x in p["d"]] == [F(r[1]) for r in rows], "d mismatch vs mean.txt")
    check([[F(parse_int(x), unit * unit) for x in r] for r in p["C"]] == cov, "C mismatch vs cov.txt")
    ident = [[str(int(i == j)) for j in range(n)] for i in range(n)]
    check(
        p["A"] == ident and p["B"] == ident and p["epsilon"] == "0" and p["v"] == ["0"] * n,
        "Bad DESI high-H0 model structure",
    )
    check(parse_bool_list(p["nonnegative"], n) == [False] * n, "High-H0 model requires nonnegative == [False]*13")

    panels = p.get("quadrature_panels", 768)
    check(type(panels) is int and panels >= 64, "quadrature_panels must be an int >= 64")
    scale = 10**14

    def q_upper(z: F) -> F:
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
        dz = z / panels
        m_val = dz * sum(q_upper(j * dz) for j in range(panels))
        if kind == "DM_over_rs":
            check(upper >= m_val, f"DM upper bound too tight at z={z}")
        else:
            check(upper**3 >= z * m_val * m_val * h, f"DV upper bound too tight at z={z}")


from .lensing.admit import admit_jwst_cosj100018_f277w, admit_jwst_psf_nullspace
from .lensing.jackpot_and_psf import admit_jackpot_hst_4band, admit_jwst_dense_pixels, admit_jwst_finite_field
from .lensing.jackpot_chromatic import admit_jackpot_chromatic_4band
from .cosmology.admit import admit_desi_dr2_canonical_joint, admit_desi_dr2_high_h_arb
from .cosmology.cmb_admit import admit_camb_affine_neutrino_response, admit_planck_plik_contrast
from .cosmology.ladder_admit import admit_desi_pantheon_ladder
from .qcd.admit import admit_qcd_fast, admit_qcd_stellar_tov
from .qcd.phase_admit import admit_qcd_phase_thermo

ADMITTERS["jwst_cosj100018_f277w"] = admit_jwst_cosj100018_f277w
ADMITTERS["jwst_psf_nullspace"] = admit_jwst_psf_nullspace
ADMITTERS["jackpot_hst_4band"] = admit_jackpot_hst_4band
ADMITTERS["jackpot_chromatic_4band"] = admit_jackpot_chromatic_4band
ADMITTERS["jwst_finite_field"] = admit_jwst_finite_field
ADMITTERS["jwst_dense_pixels"] = admit_jwst_dense_pixels
ADMITTERS["desi_dr2_high_h_arb"] = admit_desi_dr2_high_h_arb
ADMITTERS["desi_dr2_canonical_joint"] = admit_desi_dr2_canonical_joint
ADMITTERS["desi_pantheon_ladder"] = admit_desi_pantheon_ladder
ADMITTERS["planck_plik_contrast"] = admit_planck_plik_contrast
ADMITTERS["camb_affine_neutrino_response"] = admit_camb_affine_neutrino_response
ADMITTERS["qcd_fast"] = admit_qcd_fast
ADMITTERS["qcd_stellar_tov"] = admit_qcd_stellar_tov
ADMITTERS["qcd_phase_thermo"] = admit_qcd_phase_thermo


def make_bound_admitter(name: str, data_dir: str | Path) -> Callable[[dict[str, Any]], None]:
    d = Path(data_dir)
    check(name in ADMITTERS, f"Unknown physical admitter: {name!r}")
    fn = ADMITTERS[name]

    def _bound(model: dict[str, Any]) -> None:
        fn(model, d)

    return _bound
