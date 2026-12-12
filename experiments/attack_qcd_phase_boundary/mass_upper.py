"""Bound all regular conformal stars for each fixed outer EOS by scalar comparison."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
import json
from starcream.qcd.eos import E0,K,SOLAR_KM
from inputs_eos import rows_to_points,HERE
from replay import canon,ratio,require
from extremal import bridge,energy_at_pressure
from starcream.schema import canonical_model_sha256

GRID=1<<256
def up(x):return F(-(-x.numerator*GRID//x.denominator),GRID)
def sqrtup(x):return F(isqrt(x.numerator*GRID**2//x.denominator)+1,GRID)

def shell(r2,m,lo,hi,e):
    a=6*(hi-lo)/((e+lo)*(e+3*lo));limit=3/(2*e)
    r2=up(min(limit,r2+a*max(0,1-r2/limit)))
    r=sqrtup(r2)
    m=up(min(r/2,m+max(0,r-2*m)*min(3*(hi-lo)/(e+3*lo),(hi-lo)*r**3/(m+r**3*lo))))
    return r2,m

def compute(br,nt,endpoint=None):
    pts,_=rows_to_points(br,nt,"full" if br.startswith("K-") else "linear")
    match,energy=pts[-1];base=match/E0
    require(all(0<=p<q and 0<e<f for (p,e),(q,f) in zip(pts,pts[1:])),"Invalid envelope.")
    def fcore(p):
        if endpoint is None:
            return energy/E0+3*(p-base)
        return energy_at_pressure(endpoint,p*E0)[0]/E0
    ps=[base];step=F(7,10000)
    for _ in range(360):
        ps.append(up(ps[-1]+step));step=up(step*F(207,200))
    r2=up(3/(2*fcore(ps[-1]))); m=sqrtup(r2)/2
    for lo,hi in reversed(list(zip(ps,ps[1:]))):r2,m=shell(r2,m,lo,hi,fcore(lo))
    m0=total=m
    rows=[];h=F(0)
    for (p,e),(q,f) in zip(pts,pts[1:]):
        for i in range(8):
            lo=(p+(q-p)*i/8)/E0;dp=(q-p)/(8*E0);flo=(e+(f-e)*i/8)/E0
            h=up(h+dp/(flo+lo));rows.append((lo,lo+dp,flo,h))
    for lo,hi,e,h in reversed(rows):
        r2,m=shell(r2,m,lo,hi,e);r=sqrtup(r2)
        if r<=2*m0:continue
        if r*h>=m0:
            # In this case only the direct mass bound remains available.
            total=None;break
        rmax=r/(1-r*h/m0)
        total=max(total,sqrtup(m0*m0+2*rmax**3*(rmax-2*m0)*hi))
    if total is None:
        # Restart the outer propagation without the exterior-enthalpy estimate.
        r2=up(3/(2*fcore(ps[-1])));m=sqrtup(r2)/2
        for lo,hi in reversed(list(zip(ps,ps[1:]))):r2,m=shell(r2,m,lo,hi,fcore(lo))
        for lo,hi,e,h in reversed(rows):r2,m=shell(r2,m,lo,hi,e)
        total=m
    scale=sqrtup(1/(4*F("3.14159")*E0*K))/SOLAR_KM
    return up(min(m,total)*scale)

def calculate():
    outputs=[]
    for br,nt in (("soft","1.1"),("soft","1.4"),("soft","2.0"),("intermediate","2.0"),
                  ("K-low","2.0"),("K-high","2.0")):
        outer_only=compute(br,nt)
        for scale in (None,1,2,4):
            endpoint=None if scale is None else bridge(br,nt,scale)
            if scale is not None and endpoint is None:continue
            m=outer_only if endpoint is None else min(outer_only,compute(br,nt,endpoint))
            outputs.append(dict(branch=br,nt=nt,X=scale,upper=ratio(m),upper_rounded_up=-(-m*1000//1)/1000))
    return outputs

def model_for(outputs):
    us=[F(int(row['upper'][0]),int(row['upper'][1])) for row in outputs]
    count=len(us)
    A=[[str(us[i].denominator if i==j else 0) for j in range(count)] for i in range(count)]
    B=[[str(1000 if i==j else 0) for j in range(count)] for i in range(count)]
    model=dict(kind="lifted-linear-v1",domain="phase-boundary/mass_upper",primal_exact=True,error_set="box",
        epsilon="0",A=A,d=[str(u.numerator) for u in us],B=B,g=[str(-(-u*1000//1)) for u in us],
        radii=["0"]*count,v=["0"]*count,nonnegative=[True]*count,physical=dict(cases=[[r["branch"],r["nt"],r["X"]] for r in outputs],
        bound="all regular conformal TOV stars, arbitrary central pressure; fixed outer curves",bits=256))
    cert=dict(schema="StarcreamCertificate/v1",kind="feasible",model_sha256=canonical_model_sha256(canon(model)),
              x=[str(int(u*GRID)) for u in us],x_denominator=str(GRID))
    return model,cert

if __name__=="__main__":
    rows=calculate()
    (HERE/"all_star_mass_bounds.json").write_text(json.dumps(rows,indent=2)+"\n")
    for label,obj in zip(("model","certificate"),model_for(rows)):
        (HERE/f"mass_upper.{label}.json").write_bytes(canon(obj))
