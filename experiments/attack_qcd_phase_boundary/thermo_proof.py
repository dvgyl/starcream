"""Prove both endpoint signs for the nine analytic thermodynamic density bounds."""
from fractions import Fraction as F
import json
from math import ceil, floor

from analytic_replay import polystate
from replay import HERE, canon, canonical_model_sha256, eos, require, vt
from starcream.qcd.integer_intervals import BITS


def margins(branch, density, scale):
    base = "stiff" if branch == "stiff" else "soft"
    knots = eos.knots(base)
    require(all(f-e > 3*(q-p) for (p,e),(q,f) in zip(knots,knots[1:])),
            "The low-density curve exceeds the cap.")
    p, energy = map(vt.ball, knots[-1])
    start = F("1.1")
    first = {"soft": F(3,2), "intermediate": F(4), "stiff": F(9,2)}[branch]
    segments = [(density, first)]
    if branch == "stiff" and density > F("1.5"):
        segments = [(F("1.5"), first), (density, F(11,2))]
    result = {}
    for idx, (end, gamma) in enumerate(segments):
        gamma_ball = vt.ball(gamma)
        require(energy > p/vt.ball(gamma-1), "The polytrope has no positive rest-energy term.")
        p, energy = polystate(p, energy, vt.ball(end/start), gamma)
        result[f"segment_{idx+1}_sound_speed"] = energy + p - 3*gamma_ball*p
        start = end
    mu = (p + energy)/vt.ball(F(".16")*density)
    r = vt.ball(eos.MU_H)/mu
    n_high, p_high = eos.HIGH[scale]
    rise = vt.ball(p_high) - p
    result["lower_pressure"] = rise - (energy+p)*(r**4-1)/4
    result["upper_pressure"] = vt.ball(eos.MU_H*n_high)*(1-1/(r**4))/4 - rise
    return result


def make():
    entries = json.loads((HERE/"polytropes.json").read_bytes())["thermodynamic_boundaries"]
    expected = {(branch,x) for branch in ("soft","intermediate","stiff") for x in eos.HIGH}
    require(len(entries)==len(expected) and {(e["branch"],e["X"]) for e in entries}==expected,
            "The thermodynamic report must cover all nine input pairs.")
    cases = []
    positive = []
    for item in entries:
        br, scale = item["branch"], item["X"]
        bracket = item["bracket"]
        if bracket:
            left, right = map(F,bracket)
            require(F("1.1") <= left < right <= 2 and right-left < F("1e-13"),
                    "Invalid critical-density bracket.")
            decimal = [F(floor(left*10**12),10**12),F(ceil(right*10**12),10**12)]
            require(decimal == [F(str(v)) for v in item["decimal_outer"]],
                    "Incorrect decimal display of the critical density.")
        else:
            left, right = F(2), None
        yes = margins(br,left,scale)
        low = min(v.lo for v in yes.values())
        require(low > 0, "The lower density is not strictly feasible.")
        positive.append(low)
        row = {"branch": br, "X": scale, "feasible_density":str(left),
               "feasible_slacks":{k:[str(v.lo),str(v.hi)] for k,v in yes.items()}}
        if right is not None:
            no = margins(br,right,scale)
            failed = {k:-v.hi for k,v in no.items() if v.hi < 0}
            require(bool(failed), "The upper density has no proved exclusion.")
            positive.append(max(failed.values()))
            row.update(excluded_density=str(right),excluded_conditions=sorted(failed),
                       excluded_slacks={k:[str(v.lo),str(v.hi)] for k,v in no.items()})
        cases.append(row)
    count = len(positive)
    identity = [[str(int(i==j)) for j in range(count)] for i in range(count)]
    minus_identity = [[str(-int(i==j)) for j in range(count)] for i in range(count)]
    d = [str(v) for v in positive]
    physical = {"cases":cases,"bits":BITS,"density_units":"n_sat",
                "scope":"Nested analytic Hebeler curves with the published indices and the specified decimal anchors. These are thermodynamic tests."}
    model = dict(kind="lifted-linear-v1",domain="phase-boundary/thermodynamic_roots",
                 primal_exact=True,error_set="box",epsilon="0",A=identity,d=d,B=minus_identity,
                 g=["-1"]*count,v=["0"]*count,radii=["0"]*count,nonnegative=[True]*count,
                 physical=physical)
    cert = dict(schema="StarcreamCertificate/v1",kind="feasible",
                model_sha256=canonical_model_sha256(canon(model)),x=d,x_denominator="1")
    return model, cert


def emit():
    for label, obj in zip(("model","certificate"),make()):
        (HERE/f"thermodynamic_roots.{label}.json").write_bytes(canon(obj))


if __name__ == "__main__":
    emit()
