"""End-to-end verification, solver round-trip, Opus audit regression, and Python/JS parity tests."""

from __future__ import annotations

import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from starcream.admit import list_admitters, make_bound_admitter
from starcream.schema import VerificationError, canonical_model_sha256, load_json_strict
from starcream.solver import certify_distance, certify_feasible, certify_lower
from starcream.verifier import run_hardening_tests, verify, verify_files

JS_VERIFIER = ROOT / "starcream" / "js" / "verify.mjs"
DESI_DIR = ROOT / "pre-hackathon-research" / "desi_continuous_proof"
COSMO_DATA = ROOT / "datasets" / "cosmology"
COWLS_DATA = ROOT / "datasets" / "cowls"
JACKPOT_DATA = ROOT / "datasets" / "jackpot"
CERTS = ROOT / "certificates"


def test_all_16_admitters_registered():
    expected = {
        "desi_dr2_shape",
        "desi_dr2_high_h",
        "desi_dr2_high_h_arb",
        "desi_dr2_canonical_joint",
        "desi_pantheon_ladder",
        "planck_plik_contrast",
        "camb_affine_neutrino_response",
        "jwst_cosj100018_f277w",
        "jwst_psf_nullspace",
        "jackpot_hst_4band",
        "jackpot_chromatic_4band",
        "jwst_finite_field",
        "jwst_dense_pixels",
        "qcd_fast",
        "qcd_stellar_tov",
        "qcd_phase_thermo",
    }
    got = set(list_admitters())
    assert expected <= got, f"Missing admitters: {expected - got}"
    print(f"[PASS] All {len(got)} physical admitters registered cleanly")


def test_opus_defect1_desi_box_spoof_rejected():
    """Opus Defect #1 regression: spoofing error_set='box' + huge radii on DESI model MUST fail admission."""
    m = json.loads((DESI_DIR / "high_h_model.json").read_text())
    m_spoof = copy.deepcopy(m)
    m_spoof["error_set"] = "box"
    m_spoof["primal_exact"] = True
    m_spoof["radii"] = ["999999999999"] * 13
    adm = make_bound_admitter("desi_dr2_high_h", COSMO_DATA)
    try:
        adm(m_spoof)
        raise AssertionError("Defect #1 regression: spoofed box DESI model was accepted!")
    except VerificationError:
        pass
    print("[PASS] Opus Defect #1 regression: DESI box/primal_exact spoof rejected")


def test_opus_defect3_js_duplicate_key_and_float_coo_rejected():
    """Opus Defect #3 regression: JS verify.mjs must reject duplicate keys and float COO index 1.0."""
    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        # 1. Duplicate key in model JSON
        bad_dup = td_p / "dup.json"
        bad_dup.write_text('{"kind":"lifted-linear-v1","d":["1"],"d":["2"]}')
        c_dummy = td_p / "c.json"
        c_dummy.write_text('{"schema":"StarcreamCertificate/v1","kind":"lower"}')
        # Python rejects
        try:
            load_json_strict(bad_dup.read_bytes())
            raise AssertionError("Python accepted duplicate key")
        except VerificationError:
            pass
        # JS rejects
        proc = subprocess.run(["node", str(JS_VERIFIER), str(bad_dup), str(c_dummy)], capture_output=True, text=True)
        assert proc.returncode != 0 and "Duplicate JSON key" in (proc.stdout + proc.stderr)

        # 2. Float 0.0 as COO index
        bad_coo = td_p / "coo.json"
        bad_coo.write_text(
            '{"kind":"lifted-linear-v1","A":{"format":"coo","rows":1,"cols":1,"entries":[[0,0.0,"1"]]},'
            '"B":[],"g":[],"v":["1"],"d":["10"],"epsilon":"0","nonnegative":[true],"error_set":"box","radii":["1"]}'
        )
        c_coo = td_p / "c_coo.json"
        c_coo.write_text(
            json.dumps({
                "schema": "StarcreamCertificate/v1",
                "kind": "lower",
                "w": ["1"],
                "multipliers": [],
                "model_sha256": canonical_model_sha256(bad_coo.read_bytes()),
                "claim": ["1", "1"],
            })
        )
        proc2 = subprocess.run(["node", str(JS_VERIFIER), str(bad_coo), str(c_coo)], capture_output=True, text=True)
        assert proc2.returncode != 0 and "invalid integer" in (proc2.stdout + proc2.stderr)
    print("[PASS] Opus Defect #3 regression: JS BigInt rejects duplicate JSON keys and float COO indices (0.0)")


def test_opus_defect4_homogeneous_jwst_red_tamper_and_infeasible_kind():
    """Opus Defect #4 regression: tamper-test rejects all mutations on homogeneous JWST red_5_4 AND infeasible kind works."""
    mp = CERTS / "jwst_lensing" / "red_5_4.model.json"
    cp = CERTS / "jwst_lensing" / "red_5_4.certificate.json"
    model = load_json_strict(mp.read_bytes())
    cert = load_json_strict(cp.read_bytes())
    adm = make_bound_admitter("jwst_cosj100018_f277w", COWLS_DATA)
    rows = run_hardening_tests(model, cert, admitter=adm)
    assert all(rejected for _, rejected, _ in rows), f"Tamper mutation accepted on red_5_4: {rows}"

    # Explicit kind="infeasible" check in Python + JS parity
    inf_cert = {
        "schema": "StarcreamCertificate/v1",
        "kind": "infeasible",
        "w": cert["w"],
        "multipliers": cert["multipliers"],
        "model_sha256": cert["model_sha256"],
    }
    res = verify(model, inf_cert, model_sha256=canonical_model_sha256(mp.read_bytes()))
    assert res.ok and res.kind == "infeasible" and res.margin > 0
    with tempfile.TemporaryDirectory() as td:
        icp = Path(td) / "inf.json"
        icp.write_text(json.dumps(inf_cert))
        proc = subprocess.run(["node", str(JS_VERIFIER), str(mp), str(icp)], capture_output=True, text=True, check=True)
        jo = json.loads(proc.stdout)
        assert jo["ok"] is True and jo["kind"] == "infeasible" and int(jo["margin"]) == res.margin
    print(f"[PASS] Opus Defect #4 regression: red_5_4 tamper-test rejected {len(rows)}/{len(rows)} mutations + explicit infeasible kind verified in Py/JS")


def test_opus_defect5_dense_pixel_admitter():
    """Opus Defect #5 regression: 741,817-pixel JWST dense equal-colour witnesses have full physical admission."""
    mp = CERTS / "jackpot_and_psf_cure" / "certificates" / "COSJ100018+022138_F277W_pixels_signed.model.json"
    cp = CERTS / "jackpot_and_psf_cure" / "certificates" / "COSJ100018+022138_F277W_pixels_signed.certificate.json"
    adm = make_bound_admitter("jwst_dense_pixels", COWLS_DATA)
    res = verify_files(mp, cp, admitter=adm, admitter_name="jwst_dense_pixels")
    assert res.ok and res.admission_status == "PHYSICALLY_ADMITTED" and res.kind == "feasible"
    print(f"[PASS] Opus Defect #5 regression: jwst_dense_pixels physically admitted COSJ100018 F277W full-pixel witness ({res.elapsed_ms:.1f} ms)")


def test_solver_roundtrip_and_coo():
    model_lower = {
        "kind": "lifted-linear-v1",
        "domain": "synthetic-box-lower",
        "A": {"format": "coo", "rows": 2, "cols": 2, "entries": [[0, 0, "2"], [0, 1, "1"], [1, 0, "1"], [1, 1, "2"]]},
        "B": {"format": "coo", "rows": 0, "cols": 2, "entries": []},
        "g": [],
        "v": ["2", "2"],
        "d": ["100", "50"],
        "epsilon": "0",
        "nonnegative": [True, True],
        "error_set": "box",
        "radii": ["5", "5"],
        "primal_exact": True,
    }
    cert_low, m_bytes = certify_lower(model_lower, claim_denominator=1000)
    res_low = verify(model_lower, cert_low, model_sha256=canonical_model_sha256(m_bytes))
    assert res_low.claim_float is not None and abs(res_low.claim_float - 95.0) < 1e-6
    cert_feas, m_bytes2 = certify_feasible(model_lower, x_denominator=1000, model_bytes=m_bytes)
    res_feas = verify(model_lower, cert_feas, model_sha256=canonical_model_sha256(m_bytes2))
    assert res_feas.ok and res_feas.kind == "feasible"

    m_desi = json.loads((DESI_DIR / "high_h_model.json").read_text())
    cert_dist, m_bytes_d = certify_distance(m_desi)
    res_dist = verify(m_desi, cert_dist, model_sha256=canonical_model_sha256(m_bytes_d))
    assert res_dist.claim_float is not None and res_dist.claim_float >= 39.174
    print(f"[PASS] Universal solver round-trip (COO lower, feasible, ellipsoid chi2>={res_dist.claim_float:.6f}) verified")


def test_opus_round2_hubble_ladder_jackpot_chromatic_and_qcd_phase():
    """Opus Round-2 audit regressions:
    - Attack 1 D1: desi_pantheon_ladder admits real fixed_model and rejects forged 999,999.999999 claim.
    - Attack 3 Defect #2: jackpot_chromatic_4band pins photometry.json SHA-256 and rejects 0.85x spoof.
    - Attack 4 Item #1: qcd_phase_thermo admits thermodynamic_roots & soft_X2_endpoint and rejects mutations.
    """
    # 1. Attack 1: Hubble inverse-distance-ladder admission + spoof rejection
    mp_hl = CERTS / "hubble_ladder" / "fixed_model.json"
    cp_hl = CERTS / "hubble_ladder" / "fixed_certificate.json"
    adm_hl = make_bound_admitter("desi_pantheon_ladder", COSMO_DATA)
    res_hl = verify_files(mp_hl, cp_hl, admitter=adm_hl, admitter_name="desi_pantheon_ladder")
    assert res_hl.ok and res_hl.admission_status == "PHYSICALLY_ADMITTED" and res_hl.claim_float == 1182133535.0
    m_forged = json.loads(mp_hl.read_text())
    m_forged["g"] = ["-999999999999", "0"]
    try:
        adm_hl(m_forged)
        raise AssertionError("Attack 1 D1 regression: forged 999,999.999999 Hubble ladder model was accepted!")
    except VerificationError:
        pass

    # 2. Attack 3 Defect #2: Jackpot chromatic pins photometry.json & forward.json SHA-256
    mp_jc = CERTS / "jackpot_chromatic" / "certs" / "coupled_native_F814W_upper.model.json"
    cp_jc = CERTS / "jackpot_chromatic" / "certs" / "coupled_native_F814W_upper.certificate.json"
    adm_jc = make_bound_admitter("jackpot_chromatic_4band", JACKPOT_DATA / "multiband")
    res_jc = verify_files(mp_jc, cp_jc, admitter=adm_jc, admitter_name="jackpot_chromatic_4band")
    assert res_jc.ok and res_jc.admission_status == "PHYSICALLY_ADMITTED"
    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        for f in (JACKPOT_DATA / "multiband").glob("*.fits"):
            (td_p / f.name).symlink_to(f)
        for name in ("aperture_weights.u32.zlib", "forward.json", "jwst_12088_preregistration.json"):
            (td_p / name).symlink_to(CERTS / "jackpot_chromatic" / name)
        photo = json.loads((CERTS / "jackpot_chromatic" / "photometry.json").read_text())
        for entry in photo["aperture_transfer"]:
            entry["native_to_matched"] = [v * 0.85 for v in entry["native_to_matched"]]
        (td_p / "photometry.json").write_text(json.dumps(photo))
        adm_spoof = make_bound_admitter("jackpot_chromatic_4band", td_p)
        try:
            adm_spoof(load_json_strict(mp_jc.read_bytes()))
            raise AssertionError("Attack 3 Defect #2 regression: 0.85x spoofed photometry.json was accepted!")
        except VerificationError:
            pass

    # 3. Attack 4 Item #1: QCD phase-boundary thermodynamic admission + spoof rejection
    mp_qcd = CERTS / "qcd_phase_boundary" / "thermodynamic_roots.model.json"
    cp_qcd = CERTS / "qcd_phase_boundary" / "thermodynamic_roots.certificate.json"
    adm_qcd = make_bound_admitter("qcd_phase_thermo", CERTS / "qcd_phase_boundary")
    res_qcd = verify_files(mp_qcd, cp_qcd, admitter=adm_qcd, admitter_name="qcd_phase_thermo")
    assert res_qcd.ok and res_qcd.admission_status == "PHYSICALLY_ADMITTED"
    mp_sx2 = CERTS / "qcd_phase_boundary" / "soft_X2_endpoint.model.json"
    cp_sx2 = CERTS / "qcd_phase_boundary" / "soft_X2_endpoint.certificate.json"
    res_sx2 = verify_files(mp_sx2, cp_sx2, admitter=adm_qcd, admitter_name="qcd_phase_thermo")
    assert res_sx2.ok and res_sx2.admission_status == "PHYSICALLY_ADMITTED" and res_sx2.kind == "infeasible"
    m_qcd_bad = json.loads(mp_sx2.read_text())
    m_qcd_bad["d"] = ["-1"]
    try:
        adm_qcd(m_qcd_bad)
        raise AssertionError("Attack 4 regression: tampered soft_X2_endpoint model was accepted!")
    except VerificationError:
        pass
    print("[PASS] Opus Round-2 regressions: Hubble ladder spoof, Jackpot photometry spoof, and QCD phase thermo verified")


if __name__ == "__main__":
    test_all_16_admitters_registered()
    test_opus_defect1_desi_box_spoof_rejected()
    test_opus_defect3_js_duplicate_key_and_float_coo_rejected()
    test_opus_defect4_homogeneous_jwst_red_tamper_and_infeasible_kind()
    test_opus_defect5_dense_pixel_admitter()
    test_solver_roundtrip_and_coo()
    test_opus_round2_hubble_ladder_jackpot_chromatic_and_qcd_phase()
    print("ALL STARCREAM CORE + OPUS AUDIT REGRESSION TESTS PASSED.")
