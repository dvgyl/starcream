"""Zero-dependency physical admitters for dense-QCD neutron-star EOS certificates.

Two strict admission levels (no unverified claims):
1. `qcd_fast`: Full exact physical admission (< 4 s total) for:
   - `qcd/endpoint_floor`: exact integer-power proof that sup c_s^2 > 61/204 across all 6 Hebeler x Komoltsev-Kurkela pQCD pairs.
   - `qcd/conformal_bridge`: exact rational chemical-potential switch bridging Hebeler soft (1.1 n_sat) at c_s^2 = 1/3 to central pQCD.
   - `qcd/mass_envelope`: exact rational differential-inequality all-star upper bounds covering all EOSs and arbitrary phase transitions.
2. `qcd_stellar_tov`: Full independent pure-Python 2^-256 validated interval TOV + Love number + Sturm-Liouville radial stability replay for:
   - `qcd/mass_only` (~16 s), `qcd/conformal_marginals` (~108 s), `qcd/trace_stars` (~205 s), `qcd/conformal_stars` (~225 s).
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import partial
import hashlib
import json
from math import lcm
from pathlib import Path
from typing import Any

from ..schema import check
from .endpoints import LOW, discrepancy
from .eos import HIGH, MU_H, bridge_start, conformal_match
from .global_bound import CAPS, SLOPE_CAPS, mass_upper
from .stellar_proof import (
    MARGINAL_POINTS,
    SCENARIOS,
    endpoint_witness,
    heavy_proof,
    marginal_point,
    mass_only_proof,
    root_proof,
)

UPPER = (4096, 4168, 4364, 4535, 4684, 5560, 5063, 5494)
TABLE_SHA = "a4ea73e7cecb8855ee8f90dea043de28b1c3dcf26977d4a2bc81d95f3927f693"
FAST_CASES = ("endpoint_floor", "conformal_bridge", "mass_envelope")
STELLAR_CASES = ("mass_only", "conformal_stars", "conformal_marginals", "trace_stars")


def _ratio(x) -> list[str]:
    f = F(x)
    return [str(f.numerator), str(f.denominator)]


def _expected_model(case: str) -> dict[str, Any]:
    model: dict[str, Any] = {
        "kind": "lifted-linear-v1",
        "domain": "qcd/" + case,
        "error_set": "box",
        "epsilon": "0",
        "B": [],
        "g": [],
    }
    if case in ("endpoint_floor", "mass_envelope"):
        lower = "1" if case == "endpoint_floor" else "0"
        model.update(A=[["1", "-1"]], d=[lower], radii=["0"], v=["1", "0"], nonnegative=[False, True])
        if case == "endpoint_floor":
            model["physical"] = {
                "cap": _ratio("0.299"),
                "unit": "MeV/fm^3",
                "quantity": "absolute endpoint pressure mismatch",
                "low": ["soft", "stiff"],
                "high_X": ["1", "2", "4"],
            }
        else:
            model["physical"] = {
                "quantity": "1000*(U-M)/M_sun",
                "caps": [_ratio(c) for c in SLOPE_CAPS],
                "last_two_cases": ["causal nonnegative trace", "nonnegative trace alone"],
                "upper_millisolars": list(map(str, UPPER)),
                "crust_sha256": TABLE_SHA,
            }
        return model

    model["primal_exact"] = True
    if case == "mass_only":
        model.update(
            A=[["1"]],
            d=["160"],
            v=["0"],
            radii=["0"],
            nonnegative=[True],
            physical={
                "cap": _ratio("0.26"),
                "branch": "stiff",
                "jump": ["0", "1"],
                "mass_floor": _ratio("2.08667061"),
                "crust_sha256": TABLE_SHA,
            },
        )
        return model

    scenario = "conformal_stars" if case == "conformal_bridge" else case
    jump, cap, roots, tidal = SCENARIOS[scenario]
    mu, a, b, _q, _ = conformal_match("soft", jump, 2, cap)
    _, _, pl = bridge_start("soft", jump, cap)
    coef = b - a
    right = b * MU_H**4 - a * mu**4 - 4 * (HIGH[2][1] - pl)
    den = lcm(coef.denominator, right.denominator)
    lo = mu**4
    model.update(
        A=[[str(int(coef * den))]],
        d=[str(int(right * den))],
        B=[[str(-lo.denominator)], ["1"]],
        g=[str(-lo.numerator), str(MU_H**4)],
        nonnegative=[True],
        v=["0"],
        radii=["0"],
    )
    model["physical"] = {
        "cap": _ratio(cap),
        "trace_floor": ["0", "1"],
        "branch": "soft",
        "jump_MeV_fm3": _ratio(jump),
        "pQCD_X": "2",
        "crust_sha256": TABLE_SHA,
        "variable": "switch chemical potential to the fourth power in MeV^4",
    }
    if case == "conformal_stars":
        model["A"][0].append("0")
        model["A"].append(["0", "1"])
        for row in model["B"]:
            row.append("0")
        model["d"].append("258")
        model["nonnegative"].append(True)
        model["v"].append("0")
        model["radii"].append("0")
        model["physical"]["stable_mass_floor"] = _ratio("2.08080552")
        model["physical"]["minimum_trace_of_star_at_258"] = _ratio(F(213961, 2963883))
    if case in SCENARIOS:
        model["physical"].update(
            Lambda_1p4=list(map(_ratio, tidal)),
            mass_radius_brackets={k: list(map(_ratio, vals)) for k, vals in roots.items()},
        )
    if case == "trace_stars":
        model["physical"]["intermediate_mu_ratio"] = _ratio(F(7, 6) ** 3)
    if case == "conformal_marginals":
        model["physical"]["pulsar_mass_radius_boxes"] = {str(k): list(map(_ratio, v)) for k, v in MARGINAL_POINTS.items()}
    return model


def _check_hebeler_sha(data_dir: Path) -> None:
    # Always verify the exact hebeler.csv file read by starcream.qcd.eos.knots().
    pkg_table = Path(__file__).resolve().parent / "hebeler.csv"
    check(pkg_table.is_file(), f"Missing package hebeler.csv at {pkg_table}")
    check(hashlib.sha256(pkg_table.read_bytes()).hexdigest() == TABLE_SHA, "Package hebeler.csv SHA-256 mismatch")
    ext_table = data_dir / "hebeler.csv"
    if ext_table.is_file():
        check(hashlib.sha256(ext_table.read_bytes()).hexdigest() == TABLE_SHA, "data_dir hebeler.csv SHA-256 mismatch")


def admit_qcd_fast(model_dict: dict[str, Any], data_dir: Path) -> None:
    """Admit fast (< 4 s) exact-rational QCD endpoint, bridge, and global mass-envelope proofs."""
    domain = model_dict.get("domain", "")
    check(isinstance(domain, str) and domain.startswith("qcd/"), f"Expected qcd/* domain, got {domain!r}")
    case = domain.split("/", 1)[1]
    check(case in FAST_CASES, f"Case {case!r} requires --admit qcd_stellar_tov for full validated TOV ODE replay")
    expected = _expected_model(case)
    check(json.dumps(model_dict, sort_keys=True) == json.dumps(expected, sort_keys=True), f"QCD model mismatch for {case}")

    if case == "endpoint_floor":
        outer = F(61, 204)
        check(
            outer > F(299, 1000) and all(discrepancy(l, h, outer, F(1)) for l in LOW for h in HIGH),
            "QCD endpoint pressure discrepancy proof failed",
        )
        return
    _check_hebeler_sha(data_dir)
    if case == "mass_envelope":
        check(all(1000 * mass_upper(c) < u for c, u in zip(CAPS, UPPER)), "Global TOV mass upper bound failed")
        return
    endpoint_witness("conformal_stars")


def admit_qcd_stellar_tov(model_dict: dict[str, Any], data_dir: Path) -> None:
    """Admit full pure-Python 2^-256 validated interval TOV + Love + radial-stability proofs."""
    domain = model_dict.get("domain", "")
    check(isinstance(domain, str) and domain.startswith("qcd/"), f"Expected qcd/* domain, got {domain!r}")
    case = domain.split("/", 1)[1]
    check(case in STELLAR_CASES, f"Unknown heavy QCD TOV case: {case!r}")
    expected = _expected_model(case)
    check(json.dumps(model_dict, sort_keys=True) == json.dumps(expected, sort_keys=True), f"QCD model mismatch for {case}")
    _check_hebeler_sha(data_dir)

    if case == "mass_only":
        mass_only_proof()
        return
    endpoint_witness(case)
    with ProcessPoolExecutor(max_workers=4) as pool:
        jobs = [pool.submit(heavy_proof)] if case == "conformal_stars" else []
        if case == "conformal_marginals":
            jobs.extend(pool.submit(marginal_point, pc) for pc in MARGINAL_POINTS)
        list(pool.map(partial(root_proof, scenario=case), SCENARIOS[case][2]))
        for job in jobs:
            job.result()
