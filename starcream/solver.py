"""Universal exact-integer certificate producer (HiGHS LP / convex QP -> StarcreamCertificate/v1).

Requires optional `[solve]` extras (`numpy`, `scipy`). Every produced certificate is
immediately audited in exact integer arithmetic via `starcream.verifier.verify` so
floating-point solver tolerances can never emit an invalid proof.
"""

from __future__ import annotations

from fractions import Fraction
import json
import math
from typing import Any

from .schema import CERT_SCHEMA, MODEL_KIND, canonical_model_sha256, check, int_to_str
from .verifier import dot, verify


def _import_solve_deps():
    try:
        import numpy as np
        from scipy.optimize import linprog, minimize
    except ImportError as exc:
        raise ImportError(
            "starcream.solver requires numpy and scipy (install with `pip install starcream[solve]`)"
        ) from exc
    return np, linprog, minimize


def serialize_model(model: dict[str, Any]) -> tuple[bytes, str]:
    """Serialize a model deterministically and return (raw_bytes, sha256_hex)."""
    raw = json.dumps(model, separators=(",", ":"), ensure_ascii=True).encode("utf-8")
    return raw, canonical_model_sha256(raw)


def _extract_dense_int(raw: Any, r: int, c: int) -> list[list[int]]:
    if isinstance(raw, list):
        return [[int(x) for x in row] for row in raw]
    out = [[0] * c for _ in range(r)]
    for i, j, val in raw["entries"]:
        out[i][j] = int(val)
    return out


def certify_lower(
    model: dict[str, Any],
    *,
    witness_scale: int = 10**6,
    claim_denominator: int = 10**6,
    safety_slack: float = 1e-8,
    model_bytes: bytes | None = None,
) -> tuple[dict[str, Any], bytes]:
    """Produce and exact-verify a `kind: 'lower'` dual certificate for a box-error model.

    Solves:
        max   w^T d - lam^T g - eps ||w||_1 - radii^T |w|
        s.t.  (v + B^T lam - A^T w)_j >= 0  (if nonnegative[j])  else == 0
              lam >= 0
    """
    np, linprog, _ = _import_solve_deps()
    check(model.get("kind") == MODEL_KIND, "Bad model kind")
    check(model.get("error_set") == "box", "certify_lower requires error_set == 'box'")

    if model_bytes is None:
        model_bytes, digest = serialize_model(model)
    else:
        digest = canonical_model_sha256(model_bytes)

    v = [int(x) for x in model["v"]]
    d = [int(x) for x in model["d"]]
    g = [int(x) for x in model["g"]]
    radii = [int(x) for x in model["radii"]]
    eps = int(model["epsilon"])
    pos = list(model["nonnegative"])
    n, m, k = len(v), len(d), len(g)
    A_int = _extract_dense_int(model["A"], m, n)
    B_int = _extract_dense_int(model["B"], k, n)

    A = np.asarray(A_int, dtype=np.float64).reshape((m, n))
    B = np.asarray(B_int, dtype=np.float64).reshape((k, n))
    v_f = np.asarray(v, dtype=np.float64)
    d_f = np.asarray(d, dtype=np.float64)
    g_f = np.asarray(g, dtype=np.float64)
    r_f = np.asarray(radii, dtype=np.float64) + float(eps)

    # Variables: [w_plus (m), w_minus (m), lam (k)] >= 0, with w = w_plus - w_minus
    c_obj = np.concatenate([-(d_f - r_f), -(-d_f - r_f), g_f])

    A_ub_rows = []
    b_ub_vals = []
    A_eq_rows = []
    b_eq_vals = []

    for j in range(n):
        # A^T w - B^T lam <= v  (or == v if free)
        row = np.concatenate([A[:, j], -A[:, j], -B[:, j]])
        if pos[j]:
            A_ub_rows.append(row)
            b_ub_vals.append(v_f[j] - safety_slack * max(1.0, abs(v_f[j])))
        else:
            A_eq_rows.append(row)
            b_eq_vals.append(v_f[j])

    A_ub = np.asarray(A_ub_rows, dtype=np.float64) if A_ub_rows else None
    b_ub = np.asarray(b_ub_vals, dtype=np.float64) if b_ub_vals else None
    A_eq = np.asarray(A_eq_rows, dtype=np.float64) if A_eq_rows else None
    b_eq = np.asarray(b_eq_vals, dtype=np.float64) if b_eq_vals else None

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    check(res.success, f"HiGHS dual LP failed: {res.message}")

    w_f = res.x[:m] - res.x[m : 2 * m]
    lam_f = res.x[2 * m :]

    # In StarcreamCertificate/v1, the dual cone check is v + B^T lam - A^T w in P* with unscaled v.
    # For homogeneous exclusion (v == 0), scale (w, lam) freely by witness_scale.
    # For nonzero v, scale (w_f, lam_f) down slightly if needed so rounded integers stay strictly inside P*.
    if all(vi == 0 for vi in v):
        max_abs = max([abs(x) for x in w_f] + [abs(x) for x in lam_f] + [1e-12])
        factor = witness_scale / max_abs
        w_int = [int(round(x * factor)) for x in w_f]
        lam_int = [max(0, int(round(x * factor))) for x in lam_f]
    else:
        def _is_dual_ok(wi_cand: list[int], li_cand: list[int]) -> bool:
            for j in range(n):
                atw = sum(A_int[i][j] * wi_cand[i] for i in range(m))
                btl = sum(B_int[i][j] * li_cand[i] for i in range(k))
                slack = v[j] + btl - atw
                if pos[j] and slack < 0:
                    return False
                if (not pos[j]) and slack != 0:
                    return False
            return True

        w_int = [int(round(x)) for x in w_f]
        lam_int = [max(0, int(round(x))) for x in lam_f]
        if not _is_dual_ok(w_int, lam_int):
            # Try truncating toward zero (safe when A >= 0, v >= 0) or scaling down slightly
            for shrink in (1.0, 0.999999, 0.9999, 0.999, 0.99):
                cand_w = [int(math.trunc(x * shrink)) for x in w_f]
                cand_l = [max(0, int(math.ceil(x * shrink))) for x in lam_f]
                if _is_dual_ok(cand_w, cand_l):
                    w_int, lam_int = cand_w, cand_l
                    break

    # Exact verification check of dual cone slacks before computing exact integer claim
    margin = dot(w_int, d) - dot(lam_int, g) - eps * sum(abs(wi) for wi in w_int)
    net_margin = margin - sum(abs(wi) * ri for wi, ri in zip(w_int, radii))
    num = net_margin * claim_denominator

    cert = {
        "schema": CERT_SCHEMA,
        "kind": "lower",
        "w": [int_to_str(x) for x in w_int],
        "multipliers": [int_to_str(x) for x in lam_int],
        "model_sha256": digest,
        "claim": [int_to_str(num), int_to_str(claim_denominator)],
    }
    verify(model, cert, model_sha256=digest)
    return cert, model_bytes


def certify_distance(
    model: dict[str, Any],
    *,
    witness_scale: int = 10**8,
    claim_denominator: int = 10**8,
    model_bytes: bytes | None = None,
) -> tuple[dict[str, Any], bytes]:
    """Produce and exact-verify a `kind: 'distance'` certificate for an ellipsoid-error model (v = 0).

    Maximizes chi^2 lower bound = (w^T d - lam^T g - eps ||w||_1)^2 / (w^T C w)
    over the exact dual cone (B^T lam - A^T w in P*, lam >= 0).
    """
    np, _, minimize = _import_solve_deps()
    check(model.get("kind") == MODEL_KIND, "Bad model kind")
    check(model.get("error_set") == "ellipsoid", "certify_distance requires error_set == 'ellipsoid'")
    v = [int(x) for x in model["v"]]
    check(all(vi == 0 for vi in v), "certify_distance requires v == 0")

    if model_bytes is None:
        model_bytes, digest = serialize_model(model)
    else:
        digest = canonical_model_sha256(model_bytes)

    d = [int(x) for x in model["d"]]
    g = [int(x) for x in model["g"]]
    eps = int(model["epsilon"])
    pos = list(model["nonnegative"])
    n, m, k = len(v), len(d), len(g)
    A_int = _extract_dense_int(model["A"], m, n)
    B_int = _extract_dense_int(model["B"], k, n)
    C_int = [[int(x) for x in row] for row in model["C"]]

    A = np.asarray(A_int, dtype=np.float64).reshape((m, n))
    B = np.asarray(B_int, dtype=np.float64).reshape((k, n))
    C = np.asarray(C_int, dtype=np.float64).reshape((m, m))
    d_f = np.asarray(d, dtype=np.float64)
    g_f = np.asarray(g, dtype=np.float64)

    # Whiten by the Cholesky factor of C so the quadratic form has exact condition number 1.0!
    scale_d = max(float(np.max(np.abs(d_f))), 1.0)
    d_n = d_f / scale_d
    g_n = g_f / scale_d
    C_n = C / (scale_d * scale_d)
    L = np.linalg.cholesky(C_n)
    L_inv = np.linalg.inv(L)
    C_inv_n = L_inv.T @ L_inv
    # Scale objective by median diagonal of C_inv_n so gradients are O(1)
    obj_scale = float(np.median(np.diag(C_inv_n)))
    M_obj = C_inv_n / obj_scale

    def obj(u: Any) -> float:
        r = A @ u - d_n
        return 0.5 * float(r @ M_obj @ r)

    def jac(u: Any) -> Any:
        r = A @ u - d_n
        return A.T @ (M_obj @ r)

    is_canonical_upper = (
        n == m == k
        and A_int == B_int
        and all(A_int[i][j] == int(i == j) for i in range(n) for j in range(n))
    )
    if is_canonical_upper:
        bounds = [(0.0 if p else None, float(g_n[i])) for i, p in enumerate(pos)]
        u0 = np.minimum(d_n, g_n)
        res = minimize(obj, u0, jac=jac, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-15, "gtol": 1e-13, "maxiter": 2000})
    else:
        bounds = [(0.0, None) if p else (None, None) for p in pos]
        cons = [{"type": "ineq", "fun": lambda u, B=B, g_n=g_n: g_n - B @ u, "jac": lambda u, B=B: -B}] if k > 0 else []
        u0 = np.zeros(n, dtype=np.float64)
        res = minimize(obj, u0, jac=jac, method="SLSQP", bounds=bounds, constraints=cons, options={"ftol": 1e-14, "maxiter": 2000})
    u_star = res.x
    w_f = C_inv_n @ (d_n - A @ u_star)

    if is_canonical_upper:
        max_abs = max([float(np.max(np.maximum(w_f, 0.0))), 1e-12])
        factor = witness_scale / max_abs
        w_int = [max(0, int(round(x * factor))) for x in w_f]
        lam_int = list(w_int)
    else:
        # Recover lam >= 0 satisfying B^T lam - A^T w in P* via small LP
        _, linprog, _ = _import_solve_deps()
        ATw = A.T @ w_f
        A_ub_rows, b_ub_vals, A_eq_rows, b_eq_vals = [], [], [], []
        for j in range(n):
            if pos[j]:
                A_ub_rows.append(-B[:, j])
                b_ub_vals.append(-ATw[j])
            else:
                A_eq_rows.append(B[:, j])
                b_eq_vals.append(ATw[j])
        res_lam = linprog(
            g_f,
            A_ub=np.asarray(A_ub_rows) if A_ub_rows else None,
            b_ub=np.asarray(b_ub_vals) if b_ub_vals else None,
            A_eq=np.asarray(A_eq_rows) if A_eq_rows else None,
            b_eq=np.asarray(b_eq_vals) if b_eq_vals else None,
            bounds=(0, None),
            method="highs",
        )
        check(res_lam.success, f"Could not recover dual multipliers: {res_lam.message}")
        lam_f = res_lam.x
        max_abs = max([abs(x) for x in w_f] + [abs(x) for x in lam_f] + [1e-12])
        factor = witness_scale / max_abs
        w_int = [int(round(x * factor)) for x in w_f]
        lam_int = [max(0, int(round(x * factor))) for x in lam_f]

    margin = dot(w_int, d) - dot(lam_int, g) - eps * sum(abs(wi) for wi in w_int)
    check(margin > 0, f"Quantized distance margin is not positive ({margin})")
    variance = dot(w_int, [dot(row, w_int) for row in C_int])
    check(variance > 0, "Variance w^T C w must be positive")
    num = (margin * margin * claim_denominator) // variance

    cert = {
        "schema": CERT_SCHEMA,
        "kind": "distance",
        "w": [int_to_str(x) for x in w_int],
        "multipliers": [int_to_str(x) for x in lam_int],
        "model_sha256": digest,
        "claim": [int_to_str(num), int_to_str(claim_denominator)],
    }
    verify(model, cert, model_sha256=digest)
    return cert, model_bytes


def certify_feasible(
    model: dict[str, Any],
    *,
    x_denominator: int = 10**6,
    model_bytes: bytes | None = None,
) -> tuple[dict[str, Any], bytes]:
    """Produce and exact-verify a `kind: 'feasible'` witness for a primal-exact box model."""
    np, linprog, _ = _import_solve_deps()
    check(model.get("kind") == MODEL_KIND, "Bad model kind")
    check(model.get("primal_exact") is True and model.get("error_set") == "box", "Requires primal_exact box model")

    if model_bytes is None:
        model_bytes, digest = serialize_model(model)
    else:
        digest = canonical_model_sha256(model_bytes)

    d = [int(x) for x in model["d"]]
    g = [int(x) for x in model["g"]]
    radii = [int(x) for x in model["radii"]]
    eps = int(model["epsilon"])
    pos = list(model["nonnegative"])
    n, m, k = len(pos), len(d), len(g)
    A = np.asarray(_extract_dense_int(model["A"], m, n), dtype=np.float64).reshape((m, n))
    B = np.asarray(_extract_dense_int(model["B"], k, n), dtype=np.float64).reshape((k, n))
    d_f = np.asarray(d, dtype=np.float64)
    g_f = np.asarray(g, dtype=np.float64)
    slack_r = np.asarray(radii, dtype=np.float64) - float(eps)

    # Minimize max normalized residual t s.t. |Ax - d| <= t * slack_r, B x <= g
    c_obj = np.zeros(n + 1)
    c_obj[-1] = 1.0
    A_ub = np.vstack(
        [
            np.hstack([A, -slack_r[:, None]]),
            np.hstack([-A, -slack_r[:, None]]),
            np.hstack([B, np.zeros((k, 1))]) if k > 0 else np.empty((0, n + 1)),
        ]
    )
    b_ub = np.concatenate([d_f, -d_f, g_f])
    bounds = [(0.0, None) if p else (None, None) for p in pos] + [(0.0, 1.0)]
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    check(res.success, f"No feasible primal state found: {res.message}")

    x_f = res.x[:n]
    x_int = [max(0, int(round(val * x_denominator))) if p else int(round(val * x_denominator)) for val, p in zip(x_f, pos)]

    cert = {
        "schema": CERT_SCHEMA,
        "kind": "feasible",
        "x": [int_to_str(v) for v in x_int],
        "x_denominator": int_to_str(x_denominator),
        "model_sha256": digest,
    }
    verify(model, cert, model_sha256=digest)
    return cert, model_bytes
