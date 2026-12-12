"""Regenerate the Arb enclosures, endpoint thresholds and global mass bounds."""

import json
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F

from eos import HERE
from endpoints import arb_thresholds
from global_bound import CAPS, mass_upper
from stellar_proof import (MARGINAL_POINTS, SCENARIOS, SWEEP, heavy_proof,
                           marginal_point, mass_only_proof, record, root_proof)


def task(pair):
    from validated_tov import star
    tag,arg = pair
    if tag=="mass_only":
        return tag,mass_only_proof()
    if tag=="heavy":
        return tag,heavy_proof()
    if tag=="root":
        case,target = arg
        key = "mass_"+target if case=="conformal_stars" else case+"_"+target
        return key,root_proof(target,case)
    if tag=="pulsar":
        return "marginal_pc_"+str(arg),marginal_point(arg)
    s,pc = arg
    return "cap_"+s,record(star(F(pc),jump=F(0),cap=F(s),branch="stiff"))


if __name__=="__main__":
    from validated_tov import INTEGER
    if INTEGER:
        raise ValueError("Use Arb to generate arb_results.json.")
    mesh = [("heavy",None),("mass_only",None)]
    mesh.extend(("root",(case,k)) for case,row in SCENARIOS.items() for k in row[2])
    mesh.extend(("pulsar",pc) for pc in MARGINAL_POINTS)
    mesh.extend(("sweep",x) for x in SWEEP)
    with ProcessPoolExecutor(max_workers=4) as pool:
        stars = dict(pool.map(task,mesh))
    output = dict(stars=stars,endpoint_peak_brackets=arb_thresholds(),
                  mass_upper_fractions={c:str(mass_upper(c)) for c in CAPS})
    (HERE/"arb_results.json").write_text(json.dumps(output,indent=2,sort_keys=True)+"\n")
