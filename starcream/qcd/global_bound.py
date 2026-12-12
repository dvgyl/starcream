"""Bound every regular star in the stated crust and anchor class."""

from fractions import Fraction as F
from functools import cache
from math import isqrt

from .eos import E0, K, SOLAR_KM, knots

GRID = 1 << 96
P_MAX = F("3.542")/E0
E_MIN = F("167.8")/E0
SLOPE_CAPS = ("1/3","0.35","0.40","0.45","0.50","1")
CAPS = SLOPE_CAPS+("trace","trace_only")


def up(x):
    return F(-(-x.numerator*GRID//x.denominator),GRID)


def sqrt_up(x):
    whole = x.numerator*GRID**2//x.denominator
    return F(isqrt(whole)+1,GRID)


@cache
def low_cells():
    # The EFT region only uses monotonicity and the outermost crust knot.
    table = [(p/E0,e/E0) for p,e in knots() if p<=F("0.4054")]
    table.append((P_MAX,table[-1][1]))
    rows = []
    h = F(0)
    for (p,e),(q,f) in zip(table,table[1:]):
        step = (q-p)/16
        for j in range(16):
            lo = p+j*step
            floor = e+(f-e)*j/16
            h = up(h+step/(floor+lo))
            rows.append((lo,lo+step,floor,h))
    return rows


def core_floor(p,cap):
    if cap=="trace":
        return max(E_MIN+(p-P_MAX),3*p)
    if cap=="trace_only":
        return max(E_MIN,3*p)
    return E_MIN+(p-P_MAX)/F(cap)


def shell(r2,m,lo,hi,e):
    dp = hi-lo
    A = 6*dp/((e+lo)*(e+3*lo))
    limit = 3/(2*e)
    # Solve the linear radius inequality, then use 1-exp(-t) <= t.
    r2 = up(min(limit,r2+A*max(0,1-r2/limit)))
    r = sqrt_up(r2)
    m = min(r/2,m+max(0,r-2*m)*min(3*dp/(e+3*lo),dp*r**3/(m+r**3*lo)))
    return r2,up(m)


def mass_upper(cap):
    # The mesh includes an infinite-pressure tail through its initial bound.
    pressures = [P_MAX]
    p = P_MAX
    step = F(7,10000)
    for _ in range(360):
        p = up(p+step)
        pressures.append(p)
        step = up(step*F(207,200))
    r2 = up(3/(2*core_floor(pressures[-1],cap)))
    m = sqrt_up(r2)/2
    for lo,hi in reversed(list(zip(pressures,pressures[1:]))):
        r2,m = shell(r2,m,lo,hi,core_floor(lo,cap))
    threshold = m
    total = m
    for lo,hi,e,h in reversed(low_cells()):
        r2,m = shell(r2,m,lo,hi,e)
        r = sqrt_up(r2)
        if r <= 2*threshold:
            continue
        if r*h >= threshold:
            raise ArithmeticError("The exterior radius estimate did not close.")
        outer = r/(1-r*h/threshold)
        total = max(total,sqrt_up(threshold**2+2*outer**3*(outer-2*threshold)*hi))
    # 3.14159 < pi follows, for example, from Machin's identity.
    scale = sqrt_up(1/(4*F("3.14159")*E0*K))/SOLAR_KM
    return up(min(m,total)*scale)


if __name__ == "__main__":
    for c in CAPS:
        print(c,float(mass_upper(c)))
