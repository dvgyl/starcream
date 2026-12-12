"""Recalculate the two pressure limits at the reduced mass scale.
Pass the project root and a new output path for scaled-pressure.json.
"""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import json
import runpy
import sys

if not __debug__:
    raise RuntimeError("Enable all checks.")
root,out=map(Path,sys.argv[1:])
lab=root/"pre-hackathon-research/seventh-round"
q=lab/"research-only"
r=lab/"records"
env=runpy.run_path(str(q/"pressure_check.py"))
b=env["b"]
b.read(root)
scale=F(9999,10000)
assert not out.exists()
def smaller(mass):
    m=F(mass)
    assert m in (F("2.0799995"),F("1.9999995"))
    return str(scale*m)
def recalculate(part):
    params=part["parameters"]
    params["mass"]=smaller(params["mass"])
    c=env["Single"](**params)
    inv=c.inverse()
    assert part["enthalpy_upper_numerator"]==str(inv[-1])
    def cover(row,core,depth=0):
        x,y=map(int,row[:2])
        assert x<y
        if core:
            key=row[2]
            j,d,v=c.one(x,y,key,max(90,row[3]+35))
            if j is not None:
                assert d>0 and 0<v<=b.S
                return [[str(x),str(y),key,j,str(d),str(v)]]
        else:
            j,rule,v=b.low(x,y,c.scales,part["total_radial_cells"],inv,b.down(c.start),max(40,row[2]+20))
            if j is not None:
                assert j>0 and v>0 and rule in ("mass","bridge")
                return [[str(x),str(y),j,rule,str(v)]]
        mid=(x+y)//2
        assert depth<5 and x<mid<y,(params,row)
        return (cover([x,mid]+row[2:],core,depth+1)+cover([mid,y]+row[2:],core,depth+1))
    for key in ("total","core"):
        part[key]=[v for row in part[key] for v in cover(row,key=="core")]
    print(params["t"],params.get("end","-"),params["mass"],params["cap"],len(part["total"]),len(part["core"]),flush=True)
path=r/"pressure.json"
data=json.loads(path.read_bytes())
assert data["files"]==b.FILES and data["scale"]==str(b.S)
assert data["checker_sha256"]==b.digest(q/"pressure_check.py")
assert data["common_sha256"]==b.digest(q/"check.py")
assert len(data["cases"])==2
data.update(scope="Two pressure tests at 9999/10000 of the reference mass threshold.",
            source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
            original_sha256=b.digest(path),mass_factor=str(scale))
for part in data["cases"]:
    recalculate(part)
with out.open("x") as f:
    json.dump(data,f,sort_keys=True,separators=(",",":"))
    f.write("\n")
