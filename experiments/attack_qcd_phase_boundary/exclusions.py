"""Generate and check physical contradictions that hold for arbitrary cores."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys
from starcream.qcd.eos import HIGH,MU_H
from starcream.schema import canonical_model_sha256
from inputs_eos import rows_to_points
from replay import canon,ratio,require

HERE=Path(__file__).resolve().parent
NAMES=("stiff_secant","soft_X2_endpoint","soft_X1_endpoint","Klow_X1_endpoint")

def make(name):
    if name=="stiff_secant":
        pts,_=rows_to_points("stiff","1.6")
        (p,e),(q,f)=pts[-2:]
        surplus=(f-e)/3-(q-p)
        phys=dict(test="Delta epsilon / 3 minus Delta P",units="MeV/fm^3",
                  low=[ratio(p),ratio(e)],high=[ratio(q),ratio(f)],scope="all continuations of the fixed stiff segment")
    else:
        br,nt,x={"soft_X2_endpoint":("soft","2.0",2),"soft_X1_endpoint":("soft","1.2",1),
                 "Klow_X1_endpoint":("K-low","1.2",1)}[name]
        pts,n=rows_to_points(br,nt);p,e=pts[-1];mu=(p+e)/n
        surplus=HIGH[x][1]-p-(p+e)*((MU_H/mu)**4-1)/4
        phys=dict(test="P_H minus P_t minus minimum pressure integral",branch=br,nt=nt,X=x,
                  P=ratio(p),epsilon=ratio(e),n=ratio(n),units="MeV/fm^3",scope="all high-density EOSs at this anchor")
    require(surplus<0,"This input supplies no contradiction.")
    model=dict(kind="lifted-linear-v1",domain="phase-boundary/"+name,error_set="box",epsilon="0",radii=["0"],
               A=[[str(surplus.denominator)]],d=[str(surplus.numerator)],B=[],g=[],nonnegative=[True],v=["0"],physical=phys)
    cert=dict(schema="StarcreamCertificate/v1",model_sha256=canonical_model_sha256(canon(model)),kind="infeasible",
              w=["-1"],multipliers=[])
    return model,cert,surplus

if __name__=="__main__":
    for name in NAMES:
        m,c,v=make(name)
        for label,obj in (("model",m),("certificate",c)):
            file=HERE/f"{name}.{label}.json"
            if sys.argv[1:]==["--emit"]:file.write_bytes(canon(obj))
            require(json.loads(file.read_bytes())==obj,"Physical admission failed.")
        print(name,str(v),float(v))
