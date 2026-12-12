"""Hebeler Section 7 polytropes and certified thermodynamic trust-density brackets."""
from fractions import Fraction as F
import json
from math import ceil,floor
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from starcream.qcd.eos import HIGH, MU_H, knots
import eos_family as ef

GAMMA={"soft":F(3,2),"intermediate":F(4),"stiff":F(9,2)}
def stages(br,nt):
    out=[(min(F(nt),F("1.5")) if br=="stiff" else F(nt),GAMMA[br])]
    if br=="stiff" and nt>F("1.5"):out.append((F("1.5")+(nt-F("1.5")),F(11,2)))
    return out

def physical_values(br,nt,cast):
    branch="stiff" if br=="stiff" else "soft"
    p,e=map(cast,knots(branch)[-1]); start=F("1.1")
    maximum=cast(max((q-p0)/(f-e0) for (p0,e0),(q,f) in zip(knots(branch),knots(branch)[1:])))
    for end,gamma in stages(br,nt):
        if end==start:continue
        g=cast(gamma); ratio=cast(end/start)
        q=p*(ratio**g); f=(e-p/(g-1))*ratio+q/(g-1)
        speed=g*q/(q+f)
        maximum=max(maximum,speed)
        p,e,start=q,f,end
    return p,e,maximum

def thermo():
    from flint import arb,ctx
    ctx.prec=200
    def ball(x):
        x=F(x);return arb(x.numerator)/x.denominator
    out=[]
    for br in GAMMA:
        for x,(nh,ph) in HIGH.items():
            def test(nt):
                p,e,s=physical_values(br,nt,ball)
                mu=(p+e)/ball(F(".16")*nt);h=MU_H/mu
                low=(p+e)*(h**4-1)/4
                high=ball(MU_H*nh)*(1-h**(-4))/4
                vals=[ball(F(1,3))-s,ph-p-low,high-ph+p]
                if any(v<0 for v in vals):return False
                if all(v>0 for v in vals):return True
                raise ArithmeticError("A thermodynamic comparison is inconclusive.")
            lo,hi=F("1.1"),F(2)
            if not test(lo):raise ValueError("Lower anchor excluded.")
            if test(hi):
                out.append(dict(branch=br,X=x,status="feasible to 2",bracket=None));continue
            for _ in range(47):
                m=(lo+hi)/2
                if test(m):lo=m
                else:hi=m
            out.append(dict(branch=br,X=x,status="last density with a conformal thermodynamic bridge",
                   bracket=[str(lo),str(hi)],decimal_outer=[floor(lo*10**12)/10**12,ceil(hi*10**12)/10**12]))
    return out

@lru_cache(None)
def approx_low(br,nt,res):
    rational_br=br.removeprefix("P-")
    base="stiff" if rational_br=="stiff" else "soft"
    arr=list(map(lambda row: tuple(map(float,row)),knots(base)))
    start=1.1;p,e=arr[-1]
    for end,gamma in stages(rational_br,F(str(nt))):
        g=float(gamma);end=float(end)
        if end>start:
            n=np.linspace(start,end,max(2,ceil((end-start)/res)+1))[1:]
            rs=n/start;q=p*rs**g;f=(e-p/(g-1))*rs+q/(g-1)
            arr.extend(zip(q,f));p,e=arr[-1]
        start=end
    arr=np.array(arr);b=np.diff(arr[:,1])/np.diff(arr[:,0])
    return np.column_stack((arr[:-1,0],arr[1:,0],arr[:-1,1],b)),p,e,.16*nt,physical_values(rational_br,F(str(nt)),float)[2]

def numerical_rows():
    orig=ef.low_input
    ans=[]
    try:
        for step in (.01,.0025):
            ef.low_input=lambda br,nt,crust="linear":approx_low(br,nt,step)
            for br in GAMMA:
                for nt in [i/10 for i in range(11,21)]+([1.46,1.4625] if br=="soft" else [1.775] if br=="intermediate" else []):
                    def point(j):
                        e=ef.explicit_eos("P-"+br,nt,2,1/3,j)
                        if e is None:return None
                        pp=e.first_peak(3)
                        if not pp:return None
                        at=e.at_mass(1.4,pp[0],3)
                        return [pp[0],pp[1],at[0],at[-1]] if at else None
                    at=point(0);last=(0,at);j=0
                    if at and at[-1]>579.98:
                        hit=False
                        for hi in (2,5,10,20,30,40,50,65,80):
                            r=point(hi)
                            if r and r[-1]<579.98:
                                j=brentq(lambda j:point(j)[-1]-579.98,last[0],hi);at=point(j);hit=True;break
                            if r:last=hi,r
                        if not hit:at=None
                    ans.append(dict(branch=br,nt=nt,spacing_nsat=step,X=2,jump=j,point=at))
    finally:ef.low_input=orig
    return ans

if __name__=="__main__":
    (ef.HERE/"polytropes.json").write_text(json.dumps(dict(thermodynamic_boundaries=thermo(),
        numerical_points=numerical_rows(),fields=["p_peak","M_first_peak","p14","Lambda14"]),indent=2)+"\n")
    from thermo_proof import emit
    emit()
