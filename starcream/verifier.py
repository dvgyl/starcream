"""Zero-dependency exact-integer verifier for StarcreamCertificate/v1."""

from __future__ import annotations

import copy
from fractions import Fraction
from pathlib import Path
import time
from typing import Any, Callable

from .schema import (
    CERT_SCHEMA,
    MODEL_KIND,
    VerificationError,
    VerificationResult,
    canonical_model_sha256,
    check,
    load_json_strict,
    parse_bool_list,
    parse_dense_mat,
    parse_int,
    parse_operator,
    parse_vec,
)


def dot(a: list[int], b: list[int]) -> int:
    check(len(a) == len(b), "Dot product dimension mismatch")
    return sum(x * y for x, y in zip(a, b))


def check_symmetric_pd(C: list[list[int]]) -> None:
    """Verify exact symmetry and exact rational LDL positive-definiteness of C."""
    n = len(C)
    check(n > 0 and all(len(row) == n for row in C), "Covariance matrix must be non-empty square")
    for i in range(n):
        for j in range(i + 1, n):
            check(C[i][j] == C[j][i], f"Covariance matrix is not symmetric at ({i}, {j})")
    M = [[Fraction(v) for v in row] for row in C]
    for k in range(n):
        pivot = M[k][k]
        check(pivot > 0, f"Covariance matrix is not positive definite at pivot {k}")
        for i in range(k + 1, n):
            factor = M[i][k] / pivot
            for j in range(k + 1, n):
                M[i][j] -= factor * M[k][j]


def verify(
    model: dict[str, Any],
    cert: dict[str, Any],
    *,
    model_sha256: str | None = None,
    admitter: Callable[[dict[str, Any]], None] | None = None,
    admitter_name: str | None = None,
) -> VerificationResult:
    """Verify a StarcreamCertificate/v1 object in exact integer/rational arithmetic."""
    t0 = time.perf_counter()
    check(type(model) is dict and type(cert) is dict, "Model and certificate must be JSON objects")
    check(cert.get("schema") == CERT_SCHEMA, f"Unsupported certificate schema: {cert.get('schema')!r}")
    check(model.get("kind") == MODEL_KIND, f"Unsupported model kind: {model.get('kind')!r}")

    if model_sha256 is not None:
        cert_digest = cert.get("model_sha256")
        check(
            type(cert_digest) is str and cert_digest == model_sha256,
            f"model_sha256 mismatch: expected {model_sha256}, got {cert_digest!r}",
        )
    else:
        cert_digest = cert.get("model_sha256", "")
        check(type(cert_digest) is str, "model_sha256 must be a string")

    admission_status = "ALGEBRA_ONLY"
    if admitter is not None:
        admitter(model)
        admission_status = "PHYSICALLY_ADMITTED"

    v = parse_vec(model.get("v"), name="v")
    d = parse_vec(model.get("d"), name="d")
    g = parse_vec(model.get("g"), name="g")
    n, m, k = len(v), len(d), len(g)
    check(n > 0 and m > 0, "Model must have at least 1 variable and 1 data entry")
    A = parse_operator(model.get("A"), m, n, name="A")
    B = parse_operator(model.get("B"), k, n, name="B")
    eps = parse_int(model.get("epsilon"))
    check(eps >= 0, "epsilon must be non-negative")
    pos = parse_bool_list(model.get("nonnegative"), n)
    domain = model.get("domain")
    if domain is None and isinstance(model.get("physical"), dict):
        phys = model["physical"]
        parts = [str(phys.get(k)) for k in ("lens", "band", "type") if phys.get(k)]
        domain = "/".join(parts) if parts else "unspecified"
    elif domain is None:
        domain = "unspecified"
    check(type(domain) is str, "domain must be a string")

    kind = cert.get("kind")
    dims = {"n_vars": n, "m_data": m, "k_constraints": k}

    if kind == "feasible":
        check(model.get("primal_exact") is True, "feasible certificate requires primal_exact == true")
        check(model.get("error_set") == "box", "feasible certificate requires error_set == 'box'")
        den = parse_int(cert.get("x_denominator"))
        check(den > 0, "x_denominator must be positive")
        x_int = parse_vec(cert.get("x"), n, name="x")
        for j, (is_pos, xj) in enumerate(zip(pos, x_int)):
            check((not is_pos) or xj >= 0, f"Primal non-negativity violation at index {j}")
        Bx = B.matvec(x_int)
        for i, (bxi, gi) in enumerate(zip(Bx, g)):
            check(bxi <= gi * den, f"Primal constraint B*x <= g violated at row {i}")
        radii = parse_vec(model.get("radii"), m, name="radii")
        check(all(r >= 0 for r in radii), "All radii must be non-negative")
        Ax = A.matvec(x_int)
        for i, (axi, di, ri) in enumerate(zip(Ax, d, radii)):
            check(abs(axi - di * den) + eps * den <= ri * den, f"Primal data-box violation at row {i}")
        elapsed_ms = (time.perf_counter() - t0) * 1000.0
        return VerificationResult(
            ok=True,
            kind="feasible",
            domain=domain,
            model_sha256=cert_digest,
            claim=None,
            claim_float=None,
            margin=None,
            variance=None,
            elapsed_ms=elapsed_ms,
            admission_status=admission_status,
            admitter=admitter_name,
            dimensions=dims,
        )

    check(kind in ("distance", "lower", "infeasible"), f"Unsupported certificate kind: {kind!r}")
    w = parse_vec(cert.get("w"), m, name="w")
    lam = parse_vec(cert.get("multipliers"), k, name="multipliers")
    check(all(li >= 0 for li in lam), "Dual multipliers must be non-negative")

    ATw = A.rmatvec(w)
    BTlam = B.rmatvec(lam)
    for j in range(n):
        slack = v[j] + BTlam[j] - ATw[j]
        if pos[j]:
            check(slack >= 0, f"Dual cone violation (slack < 0) at variable {j}")
        else:
            check(slack == 0, f"Dual cone violation (slack != 0 for free variable) at variable {j}")

    margin = dot(w, d) - dot(lam, g) - eps * sum(abs(wi) for wi in w)
    variance: int | None = None

    if kind == "infeasible":
        check(model.get("error_set") == "box", "infeasible certificate requires error_set == 'box'")
        check(all(vi == 0 for vi in v), "infeasible certificate requires v == 0")
        radii = parse_vec(model.get("radii"), m, name="radii")
        check(all(r >= 0 for r in radii), "All radii must be non-negative")
        net_margin = margin - sum(abs(wi) * ri for wi, ri in zip(w, radii))
        check(net_margin > 0, f"Infeasibility certificate requires positive net margin (got {net_margin})")
        elapsed_ms = (time.perf_counter() - t0) * 1000.0
        return VerificationResult(
            ok=True,
            kind="infeasible",
            domain=domain,
            model_sha256=cert_digest,
            claim=None,
            claim_float=None,
            margin=net_margin,
            variance=None,
            elapsed_ms=elapsed_ms,
            admission_status=admission_status,
            admitter=admitter_name,
            dimensions=dims,
        )

    num, den = parse_vec(cert.get("claim"), 2, name="claim")
    check(den > 0, "claim denominator must be positive")

    if kind == "distance":
        check(model.get("error_set") == "ellipsoid", "distance certificate requires error_set == 'ellipsoid'")
        check(all(vi == 0 for vi in v), "distance certificate requires v == 0")
        C = parse_dense_mat(model.get("C"), m, m, name="C")
        check_symmetric_pd(C)
        Cw = [dot(row, w) for row in C]
        variance = dot(w, Cw)
        check(variance > 0, "Quadratic form w^T C w must be positive")
        check(margin > 0, f"Dual margin must be positive for distance bound (got {margin})")
        check(num >= 0, "Distance claim numerator must be non-negative")
        check(
            margin * margin * den >= num * variance,
            "Exact Cauchy-Schwarz distance bound margin^2 * den >= num * (w^T C w) failed",
        )
    else:
        check(model.get("error_set") == "box", "lower certificate requires error_set == 'box'")
        radii = parse_vec(model.get("radii"), m, name="radii")
        check(all(r >= 0 for r in radii), "All radii must be non-negative")
        net_margin = margin - sum(abs(wi) * ri for wi, ri in zip(w, radii))
        check(net_margin * den >= num, "Exact lower bound (margin - |w|^T radii) * den >= num failed")
        margin = net_margin

    claim_frac = Fraction(num, den)
    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    return VerificationResult(
        ok=True,
        kind=kind,
        domain=domain,
        model_sha256=cert_digest,
        claim=claim_frac,
        claim_float=float(claim_frac),
        margin=margin,
        variance=variance,
        elapsed_ms=elapsed_ms,
        admission_status=admission_status,
        admitter=admitter_name,
        dimensions=dims,
    )


def verify_files(
    model_path: str | Path,
    cert_path: str | Path,
    *,
    admitter: Callable[[dict[str, Any]], None] | None = None,
    admitter_name: str | None = None,
) -> VerificationResult:
    """Load, SHA-256 check, optionally physically admit, and verify a model + certificate file pair."""
    m_bytes = Path(model_path).read_bytes()
    c_bytes = Path(cert_path).read_bytes()
    digest = canonical_model_sha256(m_bytes)
    model = load_json_strict(m_bytes)
    cert = load_json_strict(c_bytes)
    return verify(
        model,
        cert,
        model_sha256=digest,
        admitter=admitter,
        admitter_name=admitter_name,
    )


def run_hardening_tests(
    model: dict[str, Any],
    cert: dict[str, Any],
    *,
    admitter: Callable[[dict[str, Any]], None] | None = None,
) -> list[tuple[str, bool, str]]:
    """Run adversarial mutation tests proving malformed/tampered certificates are rejected."""
    results: list[tuple[str, bool, str]] = []
    kind = cert.get("kind")

    cases: list[tuple[str, dict[str, Any], dict[str, Any]]] = []

    if kind in ("distance", "lower"):
        c_float = copy.deepcopy(cert)
        c_float["claim"] = [1.5, "1"]
        cases.append(("float_claim", model, c_float))

        c_under = copy.deepcopy(cert)
        c_under["claim"] = ["1_000", "1"]
        cases.append(("underscore_int", model, c_under))

        c_nl = copy.deepcopy(cert)
        c_nl["claim"] = ["5\n", "1"]
        cases.append(("trailing_newline", model, c_nl))

        c_neg0 = copy.deepcopy(cert)
        c_neg0["claim"] = ["-0", "1"]
        cases.append(("negative_zero", model, c_neg0))

        # Inflate claim beyond tight bound (add huge delta guaranteed to violate inequality)
        c_inflate = copy.deepcopy(cert)
        num = int(cert["claim"][0])
        den = int(cert["claim"][1])
        c_inflate["claim"] = [str(num + den * 10**6 + 1), str(den)]
        cases.append(("inflated_claim", model, c_inflate))

        # Flip the sign of the first nonzero dual weight (breaks both inhomogeneous & homogeneous cones/margins)
        c_flip = copy.deepcopy(cert)
        w0 = list(c_flip["w"])
        flipped = False
        for idx, wi in enumerate(w0):
            if wi != "0":
                w0[idx] = str(-int(wi))
                flipped = True
                break
        if flipped:
            c_flip["w"] = w0
            cases.append(("negated_witness_entry", model, c_flip))

    if kind == "infeasible":
        c_flip = copy.deepcopy(cert)
        w0 = [str(-int(wi)) for wi in c_flip["w"]]
        c_flip["w"] = w0
        cases.append(("negated_infeasible_witness", model, c_flip))

    m_strbool = copy.deepcopy(model)
    m_strbool["nonnegative"] = ["false"] * len(model["nonnegative"])
    cases.append(("string_boolean_nonnegative", m_strbool, cert))

    if kind == "distance" and "C" in model:
        m_asym = copy.deepcopy(model)
        if len(m_asym["C"]) >= 2:
            m_asym["C"][0][1] = str(int(m_asym["C"][0][1]) + 1)
            cases.append(("asymmetric_covariance", m_asym, cert))
        m_zero = copy.deepcopy(model)
        m_zero["C"] = [["0"] * len(model["C"]) for _ in range(len(model["C"]))]
        cases.append(("non_pd_covariance", m_zero, cert))

    for label, m_test, c_test in cases:
        try:
            verify(m_test, c_test)
            results.append((label, False, "UNEXPECTEDLY ACCEPTED"))
        except VerificationError as exc:
            results.append((label, True, str(exc)))

    if admitter is not None and "data_unit_denominator" in model:
        m_neg = copy.deepcopy(model)
        m_neg["data_unit_denominator"] = str(-int(model["data_unit_denominator"]))
        m_neg["d"] = [str(-int(x)) for x in model["d"]]
        m_neg["g"] = [str(-int(x)) for x in model["g"]]
        try:
            admitter(m_neg)
            results.append(("negative_data_unit_denominator", False, "UNEXPECTEDLY ACCEPTED"))
        except VerificationError as exc:
            results.append(("negative_data_unit_denominator", True, str(exc)))

    return results
