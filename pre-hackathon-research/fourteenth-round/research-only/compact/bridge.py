"""Verify a common crossing of the upper matching pressures for variable outer matter."""
from bisect import bisect_left
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from math import isqrt
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions.")

N0=Q(".176")
SAT=Q(".16")
P0=Q("3.6")
E0=Q(165)
KAPPA=Q(".008")
S=10**24
GOAL=13*S//100
CELLS=160
BASE_HASH="eb9764c54e752b7b32814da6e918fd8ba997afda689d840f3f2da4e014a51b75"
ROOT_FILE="pre-hackathon-research/seventh-round/research-only/check.py"

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def load(root):
    global base
    code=root/ROOT_FILE
    assert digest(code)==BASE_HASH
    spec=spec_from_file_location("earlier",code)
    base=module_from_spec(spec)
    spec.loader.exec_module(base)
    assert base.S==S and base.N0==N0 and base.SAT==SAT
    base.read(root)

def ceil(a,b):
    assert b>0
    return -(-a//b)

def dn(x):
    return x*S//1

def up(x):
    return -dn(-x)

def fourth(x):
    return isqrt(isqrt(x))

def cube_upper(n):
    u=1<<((n.bit_length()+2)//3)
    while True:
        v=(2*u+n//(u*u))//3
        if v>=u:
            v=u+(u**3<n)
            assert (v-1)**3<n<=v**3
            return v
        u=v

def upper(n):
    return max(P0,base.edge(base.upper,n))

@cache
def factors(m):
    return base.scale(m)

def validate(first,L):
    # The pressure inequalities imply epsilon >= min(165, 100 P, 75 sqrt(P)).
    for e in [Q("1.25"),E0]:
        assert (Q(".01")+(e/80)**2)**3 <= KAPPA**3*e**4
    lo=Q(".015")
    hi=Q(75,100)**2
    assert KAPPA**3*100**4*lo<1
    assert lo<hi and 6400*(hi-Q(".01")) >= 75**2*hi
    assert all(6400*(x-Q(".01")) >= (100*x)**2 for x in [lo,hi])
    assert 39*P0<=E0 and 39**2*P0<=75**2
    assert Q(factors(L)[0],S)>=Q("260.69")*KAPPA**3
    assert Q(".05")**3 <= Q("1.5")*KAPPA**3*E0
    assert Q("1.1")<first<2
    n=first*SAT
    assert upper(n)>P0
    nodes=[n]+[x for x in base.ns if x>n]
    assert nodes[-1]==2*SAT
    for i,j in zip(nodes,nodes[1:]):
        assert E0*(j-i)/N0>Q(5,2)*(upper(j)-upper(i))>0

def pressure_list(first):
    n=first*SAT
    a,b=upper(n),upper(2*SAT)
    levels=[(P0,E0)]
    for i in range(1,65):
        x=N0+(n-N0)*i/64
        p=upper(x)
        if p>P0:
            levels.append((p,E0*x/N0))
    for j in range(1,13):
        delta=(b-a)*j/12
        levels.append((a+delta,E0*n/N0+Q(5,2)*delta))
    assert all(x<y and e<f for (x,e),(y,f) in zip(levels,levels[1:]))
    return levels

def enthalpy(levels):
    x=Q(".015")
    u=4*(1+fourth(dn(KAPPA**3*x)*S**3))
    assert dn(KAPPA**3*x)==up(KAPPA**3*x)
    u+=ceil(1+isqrt(dn(P0-Q(".01"))*S)-isqrt(dn(x-Q(".01"))*S),40)
    u+=sum(up((q-p)/(e+p)) for (p,e),(q,_) in zip(levels,levels[1:]))
    assert 0<u<S
    z=dn((1-Q(".38")/(1-Q(u,16*S))**64)/2)
    assert z>=GOAL
    return u,z

@cache
def scale_grid(n):
    # The grid coordinates are exact rationals after rounding.
    t=[S*(20*i**3*n**3-45*i**4*n*n+36*i**5*n-10*i**6)//n**6 for i in range(n+1)]
    assert t[0]==0 and t[-1]==S and all(a<b for a,b in zip(t,t[1:]))
    return t

class Cover:
    def __init__(self,first,mass):
        self.first=Q(first)
        self.mass=Q(mass)
        validate(self.first,self.mass)
        self.levels=pressure_list(self.first)
        self.H,self.high=enthalpy(self.levels)
        self.edges=[]
        slope=39*S
        prev=None
        for p,e in self.levels:
            if prev is not None:
                slope=min(slope,prev*S//up(p))
            self.edges.append((up(p),dn(e),slope))
            prev=dn(e)
        self.pressures=[row[0] for row in self.edges]

    def test(self,a,b,L,U,limit):
        x=factors(L)[0]
        m=None if U is None else factors(U)[1]
        F=3*(1+fourth((KAPPA**3*S**5//x)))
        C=ceil(3*b**3,x*dn(E0))
        t=scale_grid(CELLS)
        y=list(t)
        for k in range(1,limit+1):
            press=0
            crossing=S
            increments=[0]*(CELLS+1)
            for i in range(CELLS,0,-1):
                l,r=t[i-1:i+1]
                step=r-l
                w=cube_upper(y[i]*S**2)
                grav=w*S-2*a*l
                if grav<=0:
                    return k,"horizon",-grav
                slope=(r*S**5//w**3+a*press*S)//grav
                pl=press+step*slope//S
                h,j=fourth(pl*S**3),fourth(press*S**3)
                inc=ceil(4*step*F*S**2,(h+j)*(h*h+j*j))
                correction=max(0,C-F*S**3//(h+1)**3)
                inc+=ceil(step*correction,S)
                if press>0:
                    extra=max(C,ceil(3*S**3,100*a*press),ceil(3*b*S,75*isqrt(x*press)))
                    inc=min(inc,ceil(step*extra,S))
                    ref=press*a**4//(x*S**3)
                    idx=bisect_left(self.pressures,ref)-1
                    if idx>=0:
                        _,e,lam=self.edges[idx]
                        inc=min(inc,ceil(3*b**3*step,x*min(e,lam*ref//S)*S))
                if m is not None:
                    physical=press*a**4//(m*S**3)
                    if physical<=self.pressures[-1]:
                        crossing=min(crossing,a*l//w)
                    idx=bisect_left(self.pressures,physical)-1
                    if idx>=0:
                        inc=min(inc,ceil(3*b**3*step,x*self.edges[idx][1]*S))
                increments[i]=inc
                press=pl
            if m is not None and crossing>=GOAL:
                return k,"bridge",crossing
            total=sum(increments)
            if total<S:
                return k,"volume",S-total
            partial=0
            changed=False
            for i in range(1,CELLS+1):
                partial+=increments[i]
                if partial<y[i]:
                    y[i]=partial
                    changed=True
            if not changed:
                break
        return None,None,None

def verify(doc):
    c=Cover(doc["first"],doc["mass"])
    assert doc["scale"]==str(S) and doc["mass_cells"]==CELLS
    assert doc["checker_sha256"]==digest(Path(__file__))
    assert doc["common_sha256"]==BASE_HASH and doc["files"]==base.FILES
    cursor=S//20
    vol=[]
    crossings=[]
    horizon=0
    for lo,hi,rows in doc["cover"]:
        a,b=int(lo),int(hi)
        assert cursor==a<b<=31*S//100 and rows
        mass=c.mass
        for lower,upper_mass,k,result,value in rows:
            assert mass is not None and Q(lower)==mass and k>0
            cap=Q(upper_mass) if upper_mass is not None else None
            assert cap is None or cap>mass
            assert c.test(a,b,mass,cap,k)==(k,result,int(value))
            if result=="volume":
                assert int(value)>0
                vol.append(int(value))
            elif result=="bridge":
                assert cap is not None and int(value)>=GOAL
                crossings.append(int(value))
            else:
                assert result=="horizon" and int(value)>=0
                horizon+=1
            mass=cap
        assert mass is None
        cursor=b
    assert cursor==31*S//100
    return dict(first=str(c.first),mass=str(c.mass),volume=len(vol),crossings=len(crossings),
                horizons=horizon,smallest_volume_gap=str(min(vol)),lowest_crossing=str(min(crossings)),
                compactness_bins=len(doc["cover"]),enthalpy=str(c.H),last_bridge=str(c.high))

def main():
    load(Path(sys.argv[1]))
    obj=json.loads(Path(sys.argv[2]).read_bytes())
    print(json.dumps(verify(obj),indent=2,sort_keys=True))

if __name__=="__main__":
    main()
