"""Check the signed support of every column and the geometric transfers."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import json
import runpy
import sys
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions.")
root = Path(sys.argv[1]).resolve()
lab = root / "pre-hackathon-research/sixth-round"
checker, records = lab/"research-only", lab/"records"
order = runpy.run_path(str(checker/"order.py"))
optical = runpy.run_path(str(checker/"localization.py"))
stored = json.loads((records/"order.json").read_bytes())
kernel, measured = order["input_data"](root)
signed = sum(kernel.values())
pos = sum(x for x in kernel.values() if x > 0)
eta = (pos - signed) / signed
assert eta == F(stored["negative_mass"]) and 0 < eta < F(1,1000)
assert F("3.606")**2 > 13 and F("1.415")**2 > 2
assert F(".0610002439118")**2 + F(".06406672739724")**2 < F(".089")**2
sweeps = [order["O"]["verify"](s,kernel,signed,pos) for s in (1,-1)]
first, second = sweeps
box = {(i,j) for i in range(-50,51) for j in range(-50,51)}
assert first[0] | second[0] == box and first[0].isdisjoint(second[0])
assert first[1].isdisjoint(second[1])
assert min(abs(2*i+3*j) for i,j in first[1]|second[1]) >= 134
pivots = []
for _,_,report in sweeps:
    pivots.extend([abs(kernel[tuple(report[k])])/signed for k in ("negative_tap","positive_tap")])
assert min(pivots) > F("3e-12") and max(pivots) < F("2.23e-11")

def columns_checked(field,record):
    # The original program starts at a detector row. Start at each input here.
    d,b,_ = order["peel"](field,kernel)
    n = d.shape[0]
    cols = order["leading"](d,b,kernel,True)
    index = np.flatnonzero(order["INPUT"])
    delta = np.array([n*i+j for i,j in kernel],dtype=np.int64)
    signs = np.array([int(t<0) for t in kernel.values()],dtype=np.int32)
    total = 0
    for j in range(0,len(index),48):
        u = index[j:j+48]
        i = u[:,None] + delta[None,:]
        level = d.ravel()[i]
        active = (level>0) & (level == b.ravel()[u,None]+signs)
        for row,src in enumerate(u):
            mask = active[row]
            assert sorted((2*i[row,mask]+signs[mask]).tolist()) == sorted(cols[src])
            total += len(cols[src])
    steps = order["certificate"](cols,d)
    result = order["verify_steps"](steps,cols,d,kernel,b)
    for key,v in result.items():
        assert v == record[key]
    return dict(input_columns=len(index),leading_entries=total,steps_sha256=result["steps_sha256"])

checks = {name:columns_checked(order[name.upper()],stored[name]) for name in ("square","disk")}
geometry = optical["geometry"]([-2,2,-7,-5],optical["constants"]())
assert geometry[0]["half_width_millionths"] == 2000
assert geometry[0]["origin_disk_radius_millionths"] == 146266
cut = F("1e-15")
ratio = (1+F(1,2**33))*10000*(6*cut/10+cut*eta)
assert ratio < F(1,2)
hashes = {p.name:sha256(p.read_bytes()).hexdigest() for p in
          [Path(__file__),records/"order.json",checker/"order.py",checker/"oblique.py",
           checker/"signed_rows.py",checker/"localization.py"]}
print(json.dumps(dict(checks=checks,geometry=geometry,foreground_ratio_upper=str(ratio),
                      pivot_magnitudes=list(map(str,pivots)),sha256=hashes),sort_keys=True,indent=2))
