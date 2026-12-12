"""Verify the physical premises and the exact Starcream witness with the standard library."""

import argparse
import hashlib
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import partial
from math import lcm

from endpoints import LOW, discrepancy
from eos import HERE, HIGH, MU_H, bridge_start, conformal_match
from global_bound import CAPS, SLOPE_CAPS, mass_upper
from stellar_proof import (MARGINAL_POINTS, SCENARIOS, endpoint_witness, heavy_proof,
                           marginal_point, mass_only_proof, require, root_proof)

CASES = ("endpoint_floor","conformal_bridge","mass_envelope","mass_only",
         "conformal_stars","conformal_marginals","trace_stars")
UPPER = (4096,4168,4364,4535,4684,5560,5063,5494)
TABLE_SHA = "a4ea73e7cecb8855ee8f90dea043de28b1c3dcf26977d4a2bc81d95f3927f693"


def canonical(obj):
    return (json.dumps(obj,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()


def ratio(x):
    f = F(x)
    return [str(f.numerator),str(f.denominator)]


def model_and_witness(case):
    model = {"kind":"lifted-linear-v1","domain":"qcd/"+case,"error_set":"box",
             "epsilon":"0","B":[],"g":[]}
    cert = {"schema":"StarcreamCertificate/v1"}
    if case in ("endpoint_floor","mass_envelope"):
        # x is the physical quantity. z is the nonnegative surplus above its bound.
        lower = "1" if case=="endpoint_floor" else "0"
        model.update(A=[["1","-1"]],d=[lower],radii=["0"],v=["1","0"],nonnegative=[False,True])
        cert.update(kind="lower",claim=[lower,"1"],w=["1"],multipliers=[])
        if case=="endpoint_floor":
            model["physical"]={"cap":ratio("0.299"),"unit":"MeV/fm^3",
                               "quantity":"absolute endpoint pressure mismatch",
                               "low":["soft","stiff"],"high_X":["1","2","4"]}
        else:
            model["physical"]={"quantity":"1000*(U-M)/M_sun",
                               "caps":[ratio(c) for c in SLOPE_CAPS],
                               "last_two_cases":["causal nonnegative trace","nonnegative trace alone"],
                               "upper_millisolars":list(map(str,UPPER)),"crust_sha256":TABLE_SHA}
        return model,cert

    model["primal_exact"] = True
    if case=="mass_only":
        model.update(A=[["1"]],d=["160"],v=["0"],radii=["0"],nonnegative=[True],
                     physical={"cap":ratio("0.26"),"branch":"stiff","jump":["0","1"],
                               "mass_floor":ratio("2.08667061"),"crust_sha256":TABLE_SHA})
        cert.update(kind="feasible",x=["160"],x_denominator="1")
        return model,cert

    scenario = "conformal_stars" if case=="conformal_bridge" else case
    jump,cap,roots,tidal = SCENARIOS[scenario]
    mu,a,b,q,_ = conformal_match("soft",jump,2,cap)
    _,_,pl = bridge_start("soft",jump,cap)
    coef = b-a
    right = b*MU_H**4-a*mu**4-4*(HIGH[2][1]-pl)
    den = lcm(coef.denominator,right.denominator)
    lo = mu**4
    model.update(A=[[str(int(coef*den))]],d=[str(int(right*den))],
                 B=[[str(-lo.denominator)],["1"]],g=[str(-lo.numerator),str(MU_H**4)],
                 nonnegative=[True],v=["0"],radii=["0"])
    model["physical"]={"cap":ratio(cap),"trace_floor":["0","1"],"branch":"soft",
                       "jump_MeV_fm3":ratio(jump),"pQCD_X":"2","crust_sha256":TABLE_SHA,
                       "variable":"switch chemical potential to the fourth power in MeV^4"}
    x = [str(q.numerator)]
    if case=="conformal_stars":
        model["A"][0].append("0")
        model["A"].append(["0","1"])
        for row in model["B"]:
            row.append("0")
        model["d"].append("258")
        model["nonnegative"].append(True)
        model["v"].append("0")
        model["radii"].append("0")
        model["physical"]["stable_mass_floor"] = ratio("2.08080552")
        model["physical"]["minimum_trace_of_star_at_258"] = ratio(F(213961,2963883))
        x.append(str(258*q.denominator))
    if case in SCENARIOS:
        model["physical"].update(Lambda_1p4=list(map(ratio,tidal)),
                                 mass_radius_brackets={k:list(map(ratio,vals)) for k,vals in roots.items()})
    if case=="trace_stars":
        model["physical"]["intermediate_mu_ratio"] = ratio(F(7,6)**3)
    if case=="conformal_marginals":
        model["physical"]["pulsar_mass_radius_boxes"] = {
            str(k):list(map(ratio,v)) for k,v in MARGINAL_POINTS.items()}
    cert.update(kind="feasible",x=x,x_denominator=str(q.denominator))
    return model,cert


def verify_linear(m,c):
    # The caller has already compared every field and type with the admitted schema.
    if c["kind"]=="feasible":
        den = int(c["x_denominator"])
        x = list(map(int,c["x"]))
        require(den>0 and all(not pos or v>=0 for pos,v in zip(m["nonnegative"],x)),
                "The primal sign condition failed.")
        for matrix,data,exact in [(m["A"],m["d"],True),(m["B"],m["g"],False)]:
            for row,val in zip(matrix,data):
                r = sum(int(k)*p for k,p in zip(row,x))-int(val)*den
                require(r==0 if exact else r<=0, "A primal row failed.")
    else:
        w = list(map(int,c["w"]))
        atw = [sum(int(row[j])*v for row,v in zip(m["A"],w)) for j in range(len(m["v"]))]
        for j,x in enumerate(atw):
            slack = int(m["v"][j])-x
            require(slack>=0 if m["nonnegative"][j] else slack==0,"A dual sign condition failed.")
        require(sum(int(d)*v for v,d in zip(w,m["d"]))>=F(*map(int,c["claim"])),
                "The lower bound failed.")


def physical(case):
    if case=="endpoint_floor":
        # The larger rational cap gives a shorter integer-power comparison.
        outer = F(61,204)
        require(outer>F(299,1000) and all(discrepancy(l,h,outer,F(1)) for l in LOW for h in HIGH),
                "An endpoint discrepancy does not exceed one.")
        return
    require(hashlib.sha256((HERE/"hebeler.csv").read_bytes()).hexdigest()==TABLE_SHA,
            "The source table has changed.")
    if case=="mass_envelope":
        require(all(1000*mass_upper(c)<u for c,u in zip(CAPS,UPPER)), "A global mass bound failed.")
        return
    if case=="mass_only":
        mass_only_proof()
        return
    endpoint_witness(case if case in SCENARIOS else "conformal_stars")
    if case in SCENARIOS:
        with ProcessPoolExecutor(max_workers=4) as pool:
            jobs = [pool.submit(heavy_proof)] if case=="conformal_stars" else []
            if case=="conformal_marginals":
                jobs.extend(pool.submit(marginal_point,pc) for pc in MARGINAL_POINTS)
            list(pool.map(partial(root_proof,scenario=case),SCENARIOS[case][2]))
            for job in jobs:
                job.result()


def verify_case(case,emit=False):
    m,c = model_and_witness(case)
    mp,cp = (HERE/(case+s) for s in (".model.json",".certificate.json"))
    if emit:
        mp.write_bytes(canonical(m))
        c["model_sha256"] = hashlib.sha256(mp.read_bytes()).hexdigest()
        cp.write_bytes(canonical(c))
        return
    raw = mp.read_bytes()
    require(raw==canonical(m), "The model differs from its physical definition.")
    c["model_sha256"] = hashlib.sha256(raw).hexdigest()
    require(cp.read_bytes()==canonical(c), "The certificate differs from its exact witness.")
    verify_linear(m,c)
    physical(case)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases",nargs="*",metavar="CASE")
    parser.add_argument("--emit",action="store_true",help="Write the canonical file pairs.")
    args = parser.parse_args()
    os.environ["STARCREAM_TOV_ARITHMETIC"] = "integer"
    for case in args.cases or CASES:
        require(case in CASES,"Unknown certificate.")
        start = time.perf_counter()
        verify_case(case,args.emit)
        print(f"{case} {'written' if args.emit else 'physically verified'} in "
              f"{(time.perf_counter()-start)*1000:.3f} ms",flush=True)
