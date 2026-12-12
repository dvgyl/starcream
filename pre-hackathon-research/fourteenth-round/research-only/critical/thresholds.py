"""Convert an enclosure of the Lane–Emden constant to mass and pressure thresholds."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions.")

def four_pi(k):
    return 16*sum(Q((-1)**i,(2*i+1)*j**(2*i+1)) for j in [2,3] for i in range(k))

def interval(lo,hi,power,digits):
    unit=10**digits
    assert 0<lo<=hi<10
    def root(y):
        a,c=0,10*unit
        while c-a>1:
            m=(a+c)//2
            if m**power*y.denominator <= y.numerator*unit**power:
                a=m
            else:
                c=m
        return a
    a,c=root(lo),1+root(hi)
    assert Q(a,unit)**power<=lo<=hi<Q(c,unit)**power
    return [f"{t//unit}.{t%unit:0{digits}d}" for t in (a,c)]

def evaluate(lane):
    den=lane["denominator"]
    lo,hi=[Q(v,den) for v in lane["mass_constant"]]
    a,b=[Q(v,den) for v in lane["first_zero"]]
    assert Q("6.89")<a<=b<Q("6.90")
    assert Q("2.01")<lo<=hi<Q("2.02")
    assert 3*Q("6.90")**3 < 128*lo**3
    assert Q(".05")**3 <= Q("1.5")*165*Q(".008")**3
    for e in (Q("1.25"),Q(165)):
        assert (Q(".01")+(e/80)**2)**3 < Q(".008")**3*e**4
    assert 27 < 165**4*Q(".008")**3
    c=299792458
    k=Q("6.67430e-11")*Q("1.602176634e38")/c**4
    sun=Q("1.3271244e20")/(1000*c*c)
    x1,x2=[four_pi(n)*k*sun**2 for n in (64,65)]
    r1,r2=64*lo**2,64*hi**2
    old_lo,old_hi=[Q(z,den) for z in lane["limiting_coefficient"]]
    assert r1<=old_hi and old_lo<=r2
    masses=["1.9497","1.95","1.995","1.9995","2","2.0095","2.01","2.075","2.0795","2.08"]
    thresholds={}
    for target in masses:
        t=Q(target)
        bounds=interval(x1*t*t/r2,x2*t*t/r1,3,18)
        assert Q(".008")<Q(bounds[0])<Q(bounds[1])<Q(".00845")
        if target in lane["critical_values"]:
            check=lane["critical_values"][target]
            x,y=[Q(z,den) for z in check["kappa"]]
            assert Q(bounds[0])<=y and x<=Q(bounds[1])
        thresholds[target]=bounds
    ceilings={}
    for value in [".008",".0081",".0082",".00825",".0083",".0084",".00845"]:
        z=Q(value)
        ceilings[value]=interval(r1*z**3/x2,r2*z**3/x1,2,16)
    return dict(mu_bounds=[str(lo),str(hi)],mass_thresholds=thresholds,
                dilute_mass_limits=ceilings,coefficient_upper="0.00845")

if __name__=="__main__":
    if len(sys.argv)!=2:
        raise SystemExit("Use thresholds.py LANE_EMDEN_RECORD")
    source=Path(sys.argv[1])
    digest=sha256(source.read_bytes()).hexdigest()
    assert digest=="ad948195b14d986fa7ebc419a6e97a18abf6f99426d25640fcbdf76a4742c661"
    result=evaluate(json.loads(source.read_bytes()))
    result["lane_sha256"]=digest
    print(json.dumps(result,sort_keys=True,indent=2))
