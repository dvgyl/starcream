"""Command-line interface for Starcream exact-integer proof verification."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys

from .admit import list_admitters, make_bound_admitter
from .schema import VerificationError, canonical_model_sha256, load_json_strict
from .verifier import run_hardening_tests, verify, verify_files

JS_VERIFIER = Path(__file__).resolve().parent / "js" / "verify.mjs"


def cmd_verify(args: argparse.Namespace) -> int:
    admitter = None
    if args.admit:
        if not args.data_dir:
            print("error: --data-dir is required when --admit is specified", file=sys.stderr)
            return 2
        admitter = make_bound_admitter(args.admit, args.data_dir)
    try:
        res = verify_files(args.model, args.cert, admitter=admitter, admitter_name=args.admit)
    except VerificationError as exc:
        if args.json:
            print(json.dumps({"ok": False, "error": str(exc)}, indent=2))
        else:
            print(f"REJECTED: {exc}", file=sys.stderr)
        return 1

    if args.json:
        print(json.dumps(res.to_dict(), indent=2))
    else:
        if res.kind == "feasible":
            claim_str = "FEASIBLE"
        elif res.kind == "infeasible":
            claim_str = f"INFEASIBLE (margin={res.margin})"
        elif res.claim is not None:
            claim_str = f"{res.claim_float:.8f} ({res.claim.numerator}/{res.claim.denominator})"
        else:
            claim_str = "OK"
        print(
            f"VERIFIED [{res.admission_status}] kind={res.kind} domain={res.domain} "
            f"claim={claim_str} sha256={res.model_sha256[:12]}... ({res.elapsed_ms:.3f} ms)"
        )
    return 0


def cmd_inspect(args: argparse.Namespace) -> int:
    m_bytes = Path(args.model).read_bytes()
    c_bytes = Path(args.cert).read_bytes()
    digest = canonical_model_sha256(m_bytes)
    model = load_json_strict(m_bytes)
    cert = load_json_strict(c_bytes)
    res = verify(model, cert, model_sha256=digest)
    info = res.to_dict()
    if "w" in cert:
        nz = [(i, wi) for i, wi in enumerate(cert["w"]) if wi != "0"]
        info["nonzero_witness_count"] = len(nz)
        info["nonzero_witness_preview"] = nz[:12]
    info["error_set"] = model.get("error_set")
    info["epsilon"] = model.get("epsilon")
    print(json.dumps(info, indent=2))
    return 0


def cmd_tamper_test(args: argparse.Namespace) -> int:
    m_bytes = Path(args.model).read_bytes()
    c_bytes = Path(args.cert).read_bytes()
    digest = canonical_model_sha256(m_bytes)
    model = load_json_strict(m_bytes)
    cert = load_json_strict(c_bytes)
    admitter = make_bound_admitter(args.admit, args.data_dir) if args.admit and args.data_dir else None
    verify(model, cert, model_sha256=digest, admitter=admitter, admitter_name=args.admit)
    rows = run_hardening_tests(model, cert, admitter=admitter)
    failed = 0
    for label, rejected, detail in rows:
        status = "PASS (rejected)" if rejected else "FAIL (accepted!)"
        print(f"  {status:18s} {label:32s} -> {detail}")
        if not rejected:
            failed += 1
    print(f"Tamper suite: {len(rows) - failed}/{len(rows)} adversarial mutations rejected.")
    return 0 if failed == 0 else 1


def _check_js_parity(py_res, js_out: dict) -> None:
    if js_out.get("ok") is not True:
        raise VerificationError(f"JS verifier returned ok={js_out.get('ok')!r}")
    if js_out.get("model_sha256") != py_res.model_sha256:
        raise VerificationError(f"JS/Python model_sha256 mismatch: {js_out.get('model_sha256')} != {py_res.model_sha256}")
    if js_out.get("kind") != py_res.kind:
        raise VerificationError(f"JS/Python kind mismatch: {js_out.get('kind')} != {py_res.kind}")
    expected_claim = [str(py_res.claim.numerator), str(py_res.claim.denominator)] if py_res.claim is not None else None
    if js_out.get("claim") != expected_claim:
        raise VerificationError(f"JS/Python claim mismatch: {js_out.get('claim')} != {expected_claim}")


def cmd_parity_test(args: argparse.Namespace) -> int:
    admitter = make_bound_admitter(args.admit, args.data_dir) if args.admit and args.data_dir else None
    try:
        py_res = verify_files(args.model, args.cert, admitter=admitter, admitter_name=args.admit)
    except (VerificationError, ValueError, ArithmeticError) as exc:
        print(f"Python verifier failed: {exc}", file=sys.stderr)
        return 1
    proc = subprocess.run(
        ["node", str(JS_VERIFIER), str(args.model), str(args.cert), "--negative-tests"],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        print("JS verifier failed:\n" + proc.stdout + proc.stderr, file=sys.stderr)
        return 1
    js_out = json.loads(proc.stdout)
    try:
        _check_js_parity(py_res, js_out)
    except VerificationError as exc:
        print(f"PARITY MISMATCH: {exc}", file=sys.stderr)
        return 1
    print(
        f"PARITY PASS: Python ({py_res.elapsed_ms:.3f} ms) == JS BigInt ({js_out['elapsed_ms']:.3f} ms) "
        f"| negative_tests_rejected={js_out['negative_tests_rejected']}/{js_out['negative_tests_total']} "
        f"| sha256={py_res.model_sha256[:12]}..."
    )
    return 0


def cmd_suite(args: argparse.Namespace) -> int:
    manifest_path = Path(args.manifest).resolve()
    base = manifest_path.parent
    manifest = load_json_strict(manifest_path.read_bytes())
    entries = manifest.get("certificates", [])
    if not isinstance(entries, list) or not entries:
        print("error: manifest contains no certificates", file=sys.stderr)
        return 2
    ok_count = 0
    for item in entries:
        cid = item["id"]
        m_path = (base / item["model"]).resolve()
        c_path = (base / item["certificate"]).resolve()
        adm_name = item.get("admitter")
        admitter = None
        if adm_name:
            data_dir = (base / item["data_dir"]).resolve()
            admitter = make_bound_admitter(adm_name, data_dir)
        try:
            res = verify_files(m_path, c_path, admitter=admitter, admitter_name=adm_name)
            js_ok = ""
            if args.js:
                proc = subprocess.run(
                    ["node", str(JS_VERIFIER), str(m_path), str(c_path)],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                if proc.returncode != 0:
                    raise VerificationError(f"JS parity failed: {proc.stderr.strip()}")
                js_out = json.loads(proc.stdout)
                _check_js_parity(res, js_out)
                js_ok = f" | JS={js_out['elapsed_ms']:.3f}ms"
            if res.kind == "feasible":
                claim_str = "FEASIBLE"
            elif res.kind == "infeasible":
                claim_str = "INFEASIBLE"
            elif res.claim_float is not None:
                claim_str = f"{res.claim_float:.6f}"
            else:
                claim_str = "OK"
            print(
                f"PASS  {cid:34s} [{res.admission_status:19s}] kind={res.kind:10s} "
                f"claim={claim_str:14s} py={res.elapsed_ms:.3f}ms{js_ok}"
            )
            ok_count += 1
        except (VerificationError, ValueError, ArithmeticError) as exc:
            print(f"FAIL  {cid:34s} -> {exc}", file=sys.stderr)
    print(f"Suite summary: {ok_count}/{len(entries)} certificates verified.")
    return 0 if ok_count == len(entries) else 1


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="starcream", description="Exact-integer proof verifier for astrophysics.")
    sub = p.add_subparsers(dest="cmd", required=True)

    p_ver = sub.add_parser("verify", help="Verify a model.json + certificate.json pair.")
    p_ver.add_argument("model")
    p_ver.add_argument("cert")
    p_ver.add_argument("--admit", choices=list_admitters(), help="Run physical admission from raw data.")
    p_ver.add_argument("--data-dir", help="Raw data directory for physical admission.")
    p_ver.add_argument("--json", action="store_true", help="Emit JSON output.")
    p_ver.set_defaults(func=cmd_verify)

    p_ins = sub.add_parser("inspect", help="Inspect dimensions, witness support, and verified metrics.")
    p_ins.add_argument("model")
    p_ins.add_argument("cert")
    p_ins.set_defaults(func=cmd_inspect)

    p_tmp = sub.add_parser("tamper-test", help="Run adversarial mutation tests against a verified certificate.")
    p_tmp.add_argument("model")
    p_tmp.add_argument("cert")
    p_tmp.add_argument("--admit", choices=list_admitters())
    p_tmp.add_argument("--data-dir")
    p_tmp.set_defaults(func=cmd_tamper_test)

    p_par = sub.add_parser("parity-test", help="Verify Python int/Fraction vs JavaScript BigInt parity.")
    p_par.add_argument("model")
    p_par.add_argument("cert")
    p_par.add_argument("--admit", choices=list_admitters())
    p_par.add_argument("--data-dir")
    p_par.set_defaults(func=cmd_parity_test)

    p_sui = sub.add_parser("suite", help="Verify all certificates declared in a suite manifest JSON.")
    p_sui.add_argument("manifest")
    p_sui.add_argument("--js", action="store_true", help="Also run Node BigInt parity check on every entry.")
    p_sui.set_defaults(func=cmd_suite)

    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
