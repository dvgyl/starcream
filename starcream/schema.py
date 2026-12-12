"""Canonical schema and strict Opus-hardened parsers for StarcreamCertificate/v1."""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
import hashlib
import json
import re
from typing import Any

CERT_SCHEMA = "StarcreamCertificate/v1"
MODEL_KIND = "lifted-linear-v1"
INT_RE = re.compile(r"(?:0|-?[1-9][0-9]{0,1023})")


class VerificationError(ValueError):
    """Raised when a model or certificate fails canonical parsing, admission, or verification."""


@dataclass(frozen=True)
class VerificationResult:
    """Structured result of verifying a StarcreamCertificate/v1 payload."""

    ok: bool
    kind: str
    domain: str
    model_sha256: str
    claim: Fraction | None
    claim_float: float | None
    margin: int | None
    variance: int | None
    elapsed_ms: float
    admission_status: str = "ALGEBRA_ONLY"
    admitter: str | None = None
    dimensions: dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "ok": self.ok,
            "kind": self.kind,
            "domain": self.domain,
            "model_sha256": self.model_sha256,
            "claim": [str(self.claim.numerator), str(self.claim.denominator)] if self.claim is not None else None,
            "claim_float": self.claim_float,
            "margin": str(self.margin) if self.margin is not None else None,
            "variance": str(self.variance) if self.variance is not None else None,
            "elapsed_ms": round(self.elapsed_ms, 4),
            "admission_status": self.admission_status,
            "admitter": self.admitter,
            "dimensions": dict(self.dimensions),
        }


def check(ok: bool, msg: str = "Certificate verification failed") -> None:
    if not ok:
        raise VerificationError(msg)


def int_to_str(val: int) -> str:
    check(type(val) is int, f"Expected Python int, got {type(val).__name__}")
    s = str(val)
    check(INT_RE.fullmatch(s) is not None, f"Integer exceeds canonical length: {s[:24]}...")
    return s


def parse_int(val: Any) -> int:
    """Parse a strict canonical base-10 integer string (rejects floats, -0, underscores, whitespace)."""
    check(
        type(val) is str and INT_RE.fullmatch(val) is not None,
        f"Invalid canonical integer string: {val!r}",
    )
    return int(val)


def parse_bool_list(vals: Any, n: int) -> list[bool]:
    check(isinstance(vals, list) and len(vals) == n, f"Expected nonnegative list of length {n}")
    check(all(type(b) is bool for b in vals), "nonnegative entries must be strict JSON booleans")
    return list(vals)


def parse_vec(vals: Any, n: int | None = None, name: str = "vector") -> list[int]:
    check(isinstance(vals, list), f"{name} must be a JSON array")
    if n is not None:
        check(len(vals) == n, f"{name} length mismatch: expected {n}, got {len(vals)}")
    return [parse_int(x) for x in vals]


def parse_dense_mat(mat: Any, r: int, c: int, name: str = "matrix") -> list[list[int]]:
    check(isinstance(mat, list) and len(mat) == r, f"{name} row count mismatch: expected {r}")
    return [parse_vec(row, c, name=f"{name}[{i}]") for i, row in enumerate(mat)]


@dataclass(frozen=True)
class LinearOperator:
    """Exact integer matrix represented either densely or as validated COO entries."""

    rows: int
    cols: int
    dense: list[list[int]] | None = None
    coo: list[tuple[int, int, int]] | None = None

    def matvec(self, x: list[int]) -> list[int]:
        check(len(x) == self.cols, f"matvec length mismatch: expected {self.cols}, got {len(x)}")
        if self.dense is not None:
            return [sum(a * b for a, b in zip(row, x)) for row in self.dense]
        assert self.coo is not None
        out = [0] * self.rows
        for i, j, val in self.coo:
            out[i] += val * x[j]
        return out

    def rmatvec(self, y: list[int]) -> list[int]:
        check(len(y) == self.rows, f"rmatvec length mismatch: expected {self.rows}, got {len(y)}")
        if self.dense is not None:
            out = [0] * self.cols
            for row, yi in zip(self.dense, y):
                if yi:
                    for j, aij in enumerate(row):
                        out[j] += aij * yi
            return out
        assert self.coo is not None
        out = [0] * self.cols
        for i, j, val in self.coo:
            out[j] += val * y[i]
        return out


def parse_operator(raw: Any, r: int, c: int, name: str = "matrix") -> LinearOperator:
    """Parse either a dense list[list[str]] matrix or a validated sparse COO dict."""
    if isinstance(raw, list):
        return LinearOperator(rows=r, cols=c, dense=parse_dense_mat(raw, r, c, name=name))
    check(isinstance(raw, dict), f"{name} must be a dense 2D array or sparse COO object")
    check(raw.get("format") == "coo", f"{name} sparse format must be 'coo'")
    check(type(raw.get("rows")) is int and raw["rows"] == r, f"{name}.rows mismatch")
    check(type(raw.get("cols")) is int and raw["cols"] == c, f"{name}.cols mismatch")
    entries_raw = raw.get("entries")
    check(isinstance(entries_raw, list), f"{name}.entries must be a JSON array")
    seen: set[tuple[int, int]] = set()
    entries: list[tuple[int, int, int]] = []
    for idx, item in enumerate(entries_raw):
        check(isinstance(item, list) and len(item) == 3, f"{name}.entries[{idx}] must be [i, j, val]")
        i, j, val_raw = item
        check(type(i) is int and 0 <= i < r, f"{name}.entries[{idx}] invalid row index")
        check(type(j) is int and 0 <= j < c, f"{name}.entries[{idx}] invalid col index")
        key = (i, j)
        check(key not in seen, f"{name}.entries[{idx}] duplicate coordinate {key}")
        seen.add(key)
        entries.append((i, j, parse_int(val_raw)))
    return LinearOperator(rows=r, cols=c, coo=entries)


def canonical_model_sha256(raw_bytes: bytes) -> str:
    return hashlib.sha256(raw_bytes).hexdigest()


def load_json_strict(raw_bytes: bytes) -> Any:
    """Load JSON rejecting NaN/Infinity constants and duplicate keys."""

    def reject_dupes(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            check(k not in out, f"Duplicate JSON key: {k!r}")
            out[k] = v
        return out

    def reject_constant(tok: str) -> Any:
        raise VerificationError(f"Non-standard JSON constant forbidden: {tok!r}")

    try:
        return json.loads(
            raw_bytes.decode("utf-8"),
            object_pairs_hook=reject_dupes,
            parse_constant=reject_constant,
        )
    except VerificationError:
        raise
    except Exception as exc:
        raise VerificationError(f"Invalid JSON payload: {exc}") from exc
