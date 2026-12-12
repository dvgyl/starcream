"""Convert a truncated mass bound into a bound at a specified outer radius."""
from fractions import Fraction as Q
from functools import cache
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions.")

LIGHT = 299792458
SUN = Q("1.3271244e20")/(1000*LIGHT**2)
K = Q("6.67430e-11")*Q("1.602176634e38")/LIGHT**4
ECUT = Q("1.25")
PCUT = Q(".01")+(ECUT/80)**2
KAPPA = Q(".008")

def validate():
    # The quadratic ratio has at most one interior stationary point, a minimum.
    for e in [ECUT,Q(165)]:
        assert (Q(".01")+(e/80)**2)**3 <= KAPPA**3*e**4
    assert PCUT == Q(1049,102400)

def atan_high(n):
    return sum(Q((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(53))

FOUR_PI_HIGH = 16*(atan_high(2)+atan_high(3))

@cache
def radial_terms(mass,goal,terms):
    x=mass*SUN
    y=goal*SUN
    assert 0<x<y and terms>0
    return tuple((y**(i+2)-x**(i+2))/(i+2) for i in range(terms))

def margin(mass,goal,radius,terms=24):
    # Integrate a lower geometric sum on the final mass interval.
    lo=Q(0)
    for a in reversed(radial_terms(mass,goal,terms)):
        lo=a+2*lo/radius
    return lo-FOUR_PI_HIGH*K*PCUT*radius**4

def chord_margin(mass,goal,radius):
    x,y=mass*SUN,goal*SUN
    return y*y-x*x-2*FOUR_PI_HIGH*K*PCUT*radius**4*(1-2*x/radius)

def max_radius(mass,goal,method):
    a=0
    b=100000
    while b-a>1:
        m=(a+b)//2
        if method(mass,goal,Q(m,100))>0:
            a=m
        else:
            b=m
    assert Q(a,100)>2*SUN*goal
    assert method(mass,goal,Q(a,100))>0>=method(mass,goal,Q(b,100))
    return a

def bound(lower,target):
    mass,goal=map(Q,(lower,target))
    r=max_radius(mass,goal,margin)
    c=max_radius(mass,goal,chord_margin)
    # Independent of the radius search, enclose the mass at 16 and 20 km.
    examples=[]
    for R in (16,20):
        v=mass*SUN
        x=v*v+2*FOUR_PI_HIGH*K*PCUT*R**4*(1-2*v/R)
        assert R>2*v
        from math import isqrt
        micro=isqrt((10**12*x/SUN**2)//1)+1
        examples.append(dict(radius_km=R,mass_upper_millionths=micro))
    return dict(truncated_mass=str(lower),target=str(target),
                elementary_radius_hundredths_km=c,series_radius_hundredths_km=r,
                series_margin_times_1e18=int(10**18*margin(mass,goal,Q(r,100))),
                examples=examples)

def main():
    validate()
    args=sys.argv[1:]
    if not args or len(args)%2:
        raise SystemExit("Use radius.py INNER_MASS TARGET [INNER_MASS TARGET ...]")
    rows=[bound(x,y) for x,y in zip(args[::2],args[1::2])]
    print(json.dumps(dict(pressure_cut=str(PCUT),energy_cut=str(ECUT),terms=24,rows=rows),
                     sort_keys=True,indent=2))

if __name__=="__main__":
    main()
