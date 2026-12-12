"""Zero-dependency physical admitter for the Dense-QCD conformal sound-speed
thermodynamic phase-boundary proofs (Attack 4).

Rebuilds exact 2^-256 integer-interval and exact-rational thermodynamic contradictions
and critical-density brackets (`thermodynamic_roots`, `soft_X2_endpoint`, `soft_X1_endpoint`,
`Klow_X1_endpoint`, `stiff_secant`) directly from SHA-256-verified package `hebeler.csv`
and published Koehn/Hebeler tables.

Scope note: This admitter verifies thermodynamic pQCD-matching bounds (holding for EVERY
high-density EOS with c_s^2 <= 1/3, arbitrary phase transitions, matched to pQCD at 2.6 GeV).
Stellar masses M and tidal deformabilities Lambda_1.4 are proved by pure-Python 2^-256
validated interval TOV+Love ODE integration (`starcream.qcd.validated_tov` and
`experiments/attack_qcd_phase_boundary/{replay.py,analytic_replay.py}`).
"""

from __future__ import annotations

from fractions import Fraction as F
import hashlib
import json
from math import ceil, floor
from pathlib import Path
from typing import Any

from ..schema import check
from . import eos
from .admit import TABLE_SHA as HEBELER_SHA256
from .integer_intervals import BITS, Interval, S, bounds


def ball(q: Any) -> Interval:
    if isinstance(q, Interval):
        return q
    f = F(q)
    return Interval(f.numerator) / f.denominator

PINNED_PHASE_FILES_SHA256 = {
    "polytropes.json": "f43925c2d96def29e06adcb423c1d876d2a48473a1cdaedbcf7091f58fa336bf",
    "inputs/eft_low.dat": "99a394e2a3bb45ed534063436b18926459d342679394918546e9708d182add01",
    "inputs/eft_high.dat": "d1ff4a28f85969faa2f9d69a6359eff4303220b49b93def750278080c9380a49",
}

N0 = F("0.16")
EXTRA_HEBELER = {
    "soft": (
        "2.465 183.3;2.780 198.8;3.106 214.3;3.445 229.8;3.795 245.4;"
        "4.157 261.0;4.529 276.6;4.911 292.2;5.304 307.9"
    ),
    "intermediate": (
        "3.064 183.3;4.220 198.9;5.677 214.6;7.481 230.3;9.684 246.3;"
        "12.34 262.3;15.51 278.6;19.25 295.0;23.64 311.7"
    ),
    "stiff": (
        "5.240 184.2;7.512 200.1;10.48 216.2;14.30 232.5;20.39 249.2;"
        "28.47 266.3;38.98 283.9;52.49 302.2;69.59 321.3"
    ),
}
DEFAULT_PHASE_DIR = Path(__file__).resolve().parents[2] / "certificates" / "qcd_phase_boundary"


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _ratio(x: F) -> list[str]:
    q = F(x)
    return [str(q.numerator), str(q.denominator)]


def _iroot(x: int, k: int) -> int:
    if x <= 1:
        return x
    guess = 1 << ((x.bit_length() + k - 1) // k)
    while True:
        nxt = ((k - 1) * guess + x // guess ** (k - 1)) // k
        if nxt >= guess:
            break
        guess = nxt
    check(guess**k <= x < (guess + 1) ** k, "Integer root failed.")
    return guess


def _power(x: Any, g: F) -> Any:
    g = F(g)
    check(x.lo > 0, "Nonpositive base for a rational power.")
    d = g.denominator
    if d == 1:
        return x**g.numerator if g > 0 else 1 / x ** (-g.numerator)
    f = S ** (d - 1)
    root = bounds(_iroot(x.lo * f, d), _iroot(x.hi * f, d) + 1)
    return root**g.numerator if g > 0 else 1 / root ** (-g.numerator)


def _polystate(p: Any, e: Any, r: Any, g: F) -> tuple[Any, Any]:
    q = p * _power(r, g)
    return q, (e - p / ball(g - 1)) * r + q / ball(g - 1)


def _check_pinned_inputs(phase_dir: Path) -> None:
    pkg_hebeler = Path(__file__).resolve().parent / "hebeler.csv"
    check(pkg_hebeler.is_file(), f"Missing package hebeler.csv at {pkg_hebeler}")
    check(_sha(pkg_hebeler) == HEBELER_SHA256, "Package hebeler.csv SHA-256 mismatch")
    for rel, expected in PINNED_PHASE_FILES_SHA256.items():
        p = phase_dir / rel
        check(p.is_file(), f"Missing phase-boundary input {rel} in {phase_dir}")
        check(_sha(p) == expected, f"Phase-boundary input SHA-256 mismatch: {rel}")


def _resolve_phase_dir(data_dir: Path) -> Path:
    if all((data_dir / rel).is_file() for rel in PINNED_PHASE_FILES_SHA256):
        return data_dir
    check(
        all((DEFAULT_PHASE_DIR / rel).is_file() for rel in PINNED_PHASE_FILES_SHA256),
        f"Missing QCD phase-boundary inputs in {data_dir} or {DEFAULT_PHASE_DIR}",
    )
    return DEFAULT_PHASE_DIR


def _rows_to_points(phase_dir: Path, branch: str, nt: str) -> tuple[tuple[tuple[F, F], ...], F]:
    nt_f = F(str(nt))
    if branch.startswith("K-"):
        low = [tuple(map(F, line.split())) for line in (phase_dir / "inputs/eft_low.dat").read_text().splitlines() if line.strip()]
        high = [tuple(map(F, line.split())) for line in (phase_dir / "inputs/eft_high.dat").read_text().splitlines() if line.strip()]
        target = N0 * nt_f
        points = []
        for (n, pl, el), (nh, ph, eh) in zip(low, high):
            check(n == nh, "Release grids differ.")
            if abs(n - target) < F("1e-12"):
                n = target
            if n > target:
                break
            if n > F("0.05") and abs(float(n / F("0.002")) - round(float(n / F("0.002")))) > 1e-10 and n != target:
                continue
            p, e = {"K-low": (pl, el), "K-mid": ((pl + ph) / 2, (el + eh) / 2), "K-high": (ph, eh)}[branch]
            points.append((p, e))
        check(any(abs(r[0] - target) <= F("1e-12") for r in low), "Select a tabulated density.")
        (p, e), (q, f) = points[:2]
        points.insert(0, (F(0), e - p * (f - e) / (q - p)))
        return tuple(points), target
    base = "stiff" if branch == "stiff" else "soft"
    points = list(eos.knots(base))
    for i, pair in enumerate(EXTRA_HEBELER[branch].split(";"), 12):
        if F(i, 10) > nt_f:
            break
        points.append(tuple(map(F, pair.split())))
    check(nt_f * 10 == int(nt_f * 10) and F("1.1") <= nt_f <= 2, "Invalid published density label.")
    return tuple(points), N0 * nt_f


def _margins(branch: str, density: F, scale: int) -> dict[str, Any]:
    base = "stiff" if branch == "stiff" else "soft"
    knots = eos.knots(base)
    check(all(f - e > 3 * (q - p) for (p, e), (q, f) in zip(knots, knots[1:])), "Low-density curve exceeds cap.")
    p, energy = map(ball, knots[-1])
    start = F("1.1")
    first = {"soft": F(3, 2), "intermediate": F(4), "stiff": F(9, 2)}[branch]
    segments = [(density, first)]
    if branch == "stiff" and density > F("1.5"):
        segments = [(F("1.5"), first), (density, F(11, 2))]
    result = {}
    for idx, (end, gamma) in enumerate(segments):
        gamma_ball = ball(gamma)
        check(energy > p / ball(gamma - 1), "Polytrope has no positive rest-energy term.")
        p, energy = _polystate(p, energy, ball(end / start), gamma)
        result[f"segment_{idx + 1}_sound_speed"] = energy + p - 3 * gamma_ball * p
        start = end
    mu = (p + energy) / ball(F(".16") * density)
    r = ball(eos.MU_H) / mu
    n_high, p_high = eos.HIGH[scale]
    rise = ball(p_high) - p
    result["lower_pressure"] = rise - (energy + p) * (r**4 - 1) / 4
    result["upper_pressure"] = ball(eos.MU_H * n_high) * (1 - 1 / (r**4)) / 4 - rise
    return result


def _rebuild_thermodynamic_roots(phase_dir: Path) -> dict[str, Any]:
    entries = json.loads((phase_dir / "polytropes.json").read_bytes())["thermodynamic_boundaries"]
    expected = {(branch, x) for branch in ("soft", "intermediate", "stiff") for x in eos.HIGH}
    check(
        len(entries) == len(expected) and {(e["branch"], e["X"]) for e in entries} == expected,
        "Thermodynamic report must cover all nine input pairs.",
    )
    cases = []
    positive = []
    for item in entries:
        br, scale = item["branch"], item["X"]
        bracket = item["bracket"]
        if bracket:
            left, right = map(F, bracket)
            check(F("1.1") <= left < right <= 2 and right - left < F("1e-13"), "Invalid critical-density bracket.")
            decimal = [F(floor(left * 10**12), 10**12), F(ceil(right * 10**12), 10**12)]
            check(decimal == [F(str(v)) for v in item["decimal_outer"]], "Incorrect decimal display of critical density.")
        else:
            left, right = F(2), None
        yes = _margins(br, left, scale)
        low = min(v.lo for v in yes.values())
        check(low > 0, "Lower density is not strictly feasible.")
        positive.append(low)
        row: dict[str, Any] = {
            "branch": br,
            "X": scale,
            "feasible_density": str(left),
            "feasible_slacks": {k: [str(v.lo), str(v.hi)] for k, v in yes.items()},
        }
        if right is not None:
            no = _margins(br, right, scale)
            failed = {k: -v.hi for k, v in no.items() if v.hi < 0}
            check(bool(failed), "Upper density has no proved exclusion.")
            positive.append(max(failed.values()))
            row.update(
                excluded_density=str(right),
                excluded_conditions=sorted(failed),
                excluded_slacks={k: [str(v.lo), str(v.hi)] for k, v in no.items()},
            )
        cases.append(row)
    count = len(positive)
    identity = [[str(int(i == j)) for j in range(count)] for i in range(count)]
    minus_identity = [[str(-int(i == j)) for j in range(count)] for i in range(count)]
    d = [str(v) for v in positive]
    physical = {
        "cases": cases,
        "bits": BITS,
        "density_units": "n_sat",
        "scope": "Nested analytic Hebeler curves with the published indices and the specified decimal anchors. These are thermodynamic tests.",
    }
    return dict(
        kind="lifted-linear-v1",
        domain="phase-boundary/thermodynamic_roots",
        primal_exact=True,
        error_set="box",
        epsilon="0",
        A=identity,
        d=d,
        B=minus_identity,
        g=["-1"] * count,
        v=["0"] * count,
        radii=["0"] * count,
        nonnegative=[True] * count,
        physical=physical,
    )


def _rebuild_exclusion(phase_dir: Path, name: str) -> dict[str, Any]:
    if name == "stiff_secant":
        pts, _ = _rows_to_points(phase_dir, "stiff", "1.6")
        (p, e), (q, f) = pts[-2:]
        surplus = (f - e) / 3 - (q - p)
        phys = dict(
            test="Delta epsilon / 3 minus Delta P",
            units="MeV/fm^3",
            low=[_ratio(p), _ratio(e)],
            high=[_ratio(q), _ratio(f)],
            scope="all continuations of the fixed stiff segment",
        )
    else:
        br, nt, x = {
            "soft_X2_endpoint": ("soft", "2.0", 2),
            "soft_X1_endpoint": ("soft", "1.2", 1),
            "Klow_X1_endpoint": ("K-low", "1.2", 1),
        }[name]
        pts, n = _rows_to_points(phase_dir, br, nt)
        p, e = pts[-1]
        mu = (p + e) / n
        surplus = eos.HIGH[x][1] - p - (p + e) * ((eos.MU_H / mu) ** 4 - 1) / 4
        phys = dict(
            test="P_H minus P_t minus minimum pressure integral",
            branch=br,
            nt=nt,
            X=x,
            P=_ratio(p),
            epsilon=_ratio(e),
            n=_ratio(n),
            units="MeV/fm^3",
            scope="all high-density EOSs at this anchor",
        )
    check(surplus < 0, f"Exclusion {name!r} has nonnegative surplus")
    return dict(
        kind="lifted-linear-v1",
        domain="phase-boundary/" + name,
        error_set="box",
        epsilon="0",
        radii=["0"],
        A=[[str(surplus.denominator)]],
        d=[str(surplus.numerator)],
        B=[],
        g=[],
        nonnegative=[True],
        v=["0"],
        physical=phys,
    )


def admit_qcd_phase_thermo(model: dict[str, Any], data_dir: Path) -> None:
    """Physically admit Dense-QCD conformal phase-boundary thermodynamic certificates."""
    phase_dir = _resolve_phase_dir(data_dir)
    _check_pinned_inputs(phase_dir)
    domain = model.get("domain")
    check(isinstance(domain, str) and domain.startswith("phase-boundary/"), "Bad QCD phase-boundary domain")
    name = domain.removeprefix("phase-boundary/")
    if name == "thermodynamic_roots":
        expected = _rebuild_thermodynamic_roots(phase_dir)
    elif name in ("stiff_secant", "soft_X2_endpoint", "soft_X1_endpoint", "Klow_X1_endpoint"):
        expected = _rebuild_exclusion(phase_dir, name)
    else:
        check(False, f"Unsupported qcd_phase_thermo domain: {domain!r}")
    check(
        json.dumps(model, sort_keys=True, separators=(",", ":"))
        == json.dumps(expected, sort_keys=True, separators=(",", ":")),
        f"QCD phase-boundary thermodynamic replay mismatch for {domain!r}",
    )
