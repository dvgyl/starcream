"""Mass-coordinate exploration for an uncertain low-density relation."""
from math import isqrt
from functools import cache
from fractions import Fraction as Q
from pathlib import Path
import os, time
from importlib.util import module_from_spec, spec_from_file_location
spec=spec_from_file_location("previous",Path.cwd()/"check.py")
v=module_from_spec(spec)
spec.loader.exec_module(v)
v.read(Path(os.environ['ROOT']))
S=v.S
up=v.up
dn=v.down
ceil=v.ceil

def cubetop(n):
    x=1<<((n.bit_length()+2)//3)
    while True:
        y=(2*x+n//(x*x))//3
        if y>=x:return x+(x**3<n)
        x=y

def rt4(n):
    return isqrt(isqrt(n))

@cache
def factors(m):
    return v.scale(m)

@cache
def coordinates(N):
    assert S%N**4==0
    return [S-(N-i)**4*(S//N**4) for i in range(N+1)]

def check(a,b,L,N=128,times=100,km=Q('.0058'),e=Q('165'),second=True,
          denbase=135,denend=75,U=None,levels=None,limit=0):
    # m is enclosed mass divided by total mass. w encloses the radius cubed.
    xs=factors(L)[0]
    coeff=3*(1+rt4(int(km**3*S**5/xs)))
    maxconst=ceil(3*b**3,xs*dn(e))
    xu=factors(U)[1] if U is not None else None
    t=coordinates(N)
    w=list(t)
    for it in range(1,times+1):
        y=0
        p=0
        volume=[0]*(N+1)
        crossing=S
        for i in range(N,0,-1):
            ml=t[i-1]
            dt=t[i]-ml
            radius=cubetop(w[i]*S**2)
            den=radius*S-2*a*ml
            if den<=0:return it,'horizon',-den
            slope=(ml*S**5//radius**3+a*p*S)//den
            inner=p+dt*slope//S
            ra,rb=rt4(inner*S**3),rt4(p*S**3)
            inc=ceil(4*dt*coeff*S**2,(ra+rb)*(ra*ra+rb*rb))
            correction=max(0,maxconst-coeff*S**3//(ra+1)**3)
            inc+=ceil(dt*correction,S)
            if p>0 and a>0 and second:
                extra=max(maxconst,ceil(3*S**3,denbase*a*p),ceil(3*b*S,denend*isqrt(xs*p)))
                inc=min(inc,ceil(dt*extra,S))
            if xu is not None:
                phys=p*a**4//(xu*S**3)
                if phys<=levels[-1][0]:
                    crossing=min(crossing,a*ml//radius)
                for pp,ee in reversed(levels):
                    if phys>pp:
                        inc=min(inc,ceil(3*b**3*dt,xs*ee*S))
                        break
            volume[i]=inc
            p=inner
        if limit>0 and crossing>=limit and xu is not None:return it,'bridge',crossing
        if sum(volume)<S:return it,'volume',S-sum(volume)
        for i in range(1,N+1):
            y+=volume[i]
            w[i]=min(w[i],y)
    return None, (y/S,w[N//2]/S,p/S),crossing/S
if __name__=='__main__':
    for k in ['.0056','.0058','.006']:
        for l,r in [(0,5),(5,10),(10,13),(13,15),(15,17),(17,18),(18,19),(19,20),(20,21),(21,22),(22,23),(23,24),(24,25)]:
            t=time.time()
            res=check(l*S//100,r*S//100,Q('1.9999995'),km=Q(k),N=100,times=24)
            print(k,l,r,res,round(time.time()-t,3),flush=True)
