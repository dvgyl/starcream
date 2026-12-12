"""Starcream: exact-integer proof-carrying inference for observational astrophysics."""

from .schema import (
    CERT_SCHEMA,
    INT_RE,
    MODEL_KIND,
    VerificationError,
    VerificationResult,
    canonical_model_sha256,
    int_to_str,
    parse_bool_list,
    parse_int,
)
from .verifier import (
    check_symmetric_pd,
    run_hardening_tests,
    verify,
    verify_files,
)
from .admit import ADMITTERS, admit_model, list_admitters

__all__ = [
    "ADMITTERS",
    "CERT_SCHEMA",
    "INT_RE",
    "MODEL_KIND",
    "VerificationError",
    "VerificationResult",
    "admit_model",
    "canonical_model_sha256",
    "check_symmetric_pd",
    "int_to_str",
    "list_admitters",
    "parse_bool_list",
    "parse_int",
    "run_hardening_tests",
    "verify",
    "verify_files",
]

__version__ = "0.1.0"
