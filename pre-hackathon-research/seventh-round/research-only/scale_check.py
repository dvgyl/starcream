"""Recheck the 17 stellar comparisons below the nominal mass scales.
Run with the repository root and a fresh directory for the four output files.
Use the original checkers and the separate 34-place program to verify them.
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
env=runpy.run_path(str(q/"tail_check.py"))
b=env["b"]
b.read(root)
scale=F(9999,10000)
out.mkdir(exist_ok=False)
def smaller(mass):
    m=F(mass)
    assert m in (F("2.0799995"),F("1.9999995"))
    return str(scale*m)
def recalculate(part):
    params=part["parameters"]
    params["mass"]=smaller(params["mass"])
    moving="end" in params
    if not moving:
        part["name"]="n"+params["t"]+"-M"+params["mass"].replace("/","over")+"-q"+params["cap"].replace("/","over")
    c=(env["Range"] if moving else b.Case)(**params)
    inv=c.inverse() if moving else b.inverse(c.t,c.points)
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
for name in ("primary","speed","tail","tail2"):
    path=r/(name+".json")
    data=json.loads(path.read_bytes())
    assert data["files"]==b.FILES and data["scale"]==str(b.S)
    moving="families" in data
    assert data["checker_sha256"]==b.digest(q/("tail_check.py" if moving else "check.py"))
    data.update(scope="Same pressure and speed assumptions. Multiply the reference mass limits by 9999/10000. Boundaries of closed compactness intervals can be bisected.",
                source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                original_sha256=b.digest(path),mass_factor=str(scale))
    if moving:
        for group in data["families"]:
            group["mass"]=smaller(group["mass"])
            for part in group["ranges"]:
                recalculate(part)
    else:
        for part in data["cases"]:
            recalculate(part)
    with (out/("scaled-"+name+".json")).open("x") as f:
        json.dump(data,f,sort_keys=True,separators=(",",":"))
        f.write("\n")
