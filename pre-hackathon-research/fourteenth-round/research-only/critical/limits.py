"""Verify compactness and energy covers for the variable outer pressure limits."""
from bisect import bisect_left
from fractions import Fraction as Q
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from math import isqrt
from pathlib import Path
from hashlib import sha256
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions.")

HERE=Path(__file__).resolve().parent
spec=spec_from_file_location("bridge",HERE/"bridge.py")
b=module_from_spec(spec)
spec.loader.exec_module(b)
S,GOAL,KAPPA=b.S,b.GOAL,b.KAPPA
E0,P0,N0,SAT=b.E0,b.P0,b.N0,b.SAT
dn,up,ceil=b.dn,b.up,b.ceil

def load(root):
    global v
    b.load(root)
    v=b.base

def inverse(p):
    i=bisect_left(v.upper,p)
    n,m=v.ns[i-1:i+1]
    a,c=v.upper[i-1:i+1]
    assert a<p<=c
    return n+(m-n)*(p-a)/(c-a)

def root(x,d):
    assert x>=0 and d in (2,4)
    r=isqrt(x.numerator*S**d//x.denominator)
    return r if d==2 else isqrt(r)

def log_up(z):
    # An upper bound on log(1+z) for rational z >= 0.
    assert z>=0
    d=z/(2+z)
    return 2*d+2*d**3/(3*(1-d*d))

def strip(p,q,e,f,cap):
    assert 0<=p<q and 0<e and (f is None or e<=f)
    return v.slab(p,q,e,f,cap)

class Case:
    def __init__(self,t,end,mass,cap):
        self.t,self.end,self.L,self.q=map(Q,(t,end,mass,cap))
        assert Q("1.58")<=self.t<=self.end<=2
        assert self.L>=Q("1.92") and 0<self.q<=Q(".4")
        self.alpha=1/self.q
        self.scale=b.factors(self.L)
        self.n=self.t*SAT
        last=self.end*SAT
        self.pA=b.upper(self.n)
        self.pB=b.upper(last)
        self.ratio=self.n/N0
        self.T=E0*self.ratio
        self.E=self.T+self.alpha*(self.pB-self.pA)
        assert P0<self.pA<=self.pB and self.E>self.alpha*self.pB
        knots=[self.n]+[x for x in v.ns if self.n<x<last]
        if last>self.n:
            knots.append(last)
        for x,y in zip(knots,knots[1:]):
            assert E0*(y-x)/N0>self.alpha*(b.upper(y)-b.upper(x))
        self.extra=up(log_up((self.alpha+1)*(self.pB-self.pA)/(self.T+self.pA))/(self.alpha+1))

    @lru_cache(maxsize=64)
    def knots(self,n):
        # At pressures strictly above each knot the matching density gives a floor on n.
        pts=[]
        for j in range(n+1):
            p=P0+(self.pA-P0)*j/n
            pts.append((p,inverse(p)))
        assert pts[-1]==(self.pA,self.n)
        assert pts[0][1]>=N0
        return pts

    def derivative_supports(self,mesh):
        # D(s) bounds the integral of A/n(P)-1 from s to P_A.
        vals=[(self.pA,Q(0))]
        d=0
        for (p,n),(q,m) in reversed(list(zip(mesh,mesh[1:]))):
            assert p<q and N0<=n<=m<=self.n
            d+=up((q-p)*(self.n/n-1))
            vals.append((p,Q(d,S)))
        vals.reverse()
        return vals

    def contacts(self,hi,tails):
        out=[]
        for s,d in tails:
            if d<hi:
                out.append((dn(s),dn((hi-d)/s),up(self.T+self.pA+d)))
        return out

    def budget(self,p,hi,supports):
        # Take the smaller of two pressure integrals. Maximize over the unknown density.
        assert 0<=p<self.pA and hi>0
        left,right=dn(p),up(p)
        den=dn(self.T)+left
        num=up(self.T+self.pA+hi)
        upper=ceil(num*S,den)
        for s,r,vv in supports:
            if s<right:
                continue
            stationary=ceil(num*S,den+left*r//S)
            zero=ceil(vv*S,den)
            upper=min(upper,max(stationary,zero))
        a,c=upper-S,upper+S
        assert 0<=a<c
        return self.extra+ceil(2*a*S,c)+ceil(2*a**3*S,3*c*(c*c-a*a))

    def low(self,limit,n,f,hi,supports):
        result=[]
        natural=4*(1+root(KAPPA**3*limit,4))
        held=self.extra
        if hi is not None:
            ratio=(self.T+self.pA+hi)/(self.T+self.ratio*limit)
            assert ratio>=1
            held+=up(log_up(ratio-1))
        for i in reversed(range(1,n+1)):
            p=limit*Q(i-1,n)**4
            q=limit*Q(i,n)**4
            H=ceil(natural,n)
            if p>=Q(".01"):
                H=min(H,ceil(1+root(q-Q(".01"),2)-root(p-Q(".01"),2),40))
            j=dn((q-p)/(1+Q(1+root(KAPPA**3*q,4),S)))
            h=0 if f is None else dn((q-p)/(f+q))
            bound=None
            if hi is not None:
                held+=H
                bound=max(held,self.budget(p,hi,supports))
            result.append((dn(p),up(q),up(q-p),H,h,j,bound))
        return result

    @lru_cache(maxsize=160)
    def layers(self,hi,n):
        assert n>=12 and (hi is None or hi>0)
        f=None if hi is None else self.E+hi
        limit=P0 if hi is None else min(P0,hi/(self.ratio-1))
        nominal=(self.pA-P0)/n
        count=-((limit-P0)//nominal)
        mesh=[(limit+(P0-limit)*j/count,N0) for j in range(count)]+self.knots(n)
        if count:
            assert mesh[0][0]==limit
        tails=self.derivative_supports(mesh)
        selection=[tails[(len(tails)-1)*i//16] for i in range(17)]
        sample=[] if hi is None else self.contacts(hi,selection)
        rows=self.low(limit,n,f,hi,sample)
        for i,((p,density),(q,_)) in enumerate(zip(mesh,mesh[1:])):
            cap=None
            if hi is not None:
                density=max(density,self.n*p/(p+hi))
                cap=self.budget(p,hi,sample+self.contacts(hi,[tails[i]]))
            e=E0*density/N0
            rows.insert(0,strip(p,q,e,f,cap))
        if self.pB>self.pA:
            count=-((self.pA-self.pB)//nominal)
            for j in range(count):
                p=self.pA+(self.pB-self.pA)*j/count
                q=self.pA+(self.pB-self.pA)*(j+1)/count
                e=self.T+self.alpha*(p-self.pA)
                rows.insert(0,strip(p,q,e,f,None if hi is None else self.extra))
        assert rows[0][1]==up(self.pB) and rows[-1][0]==0
        assert all((row[-1] is None)==(hi is None) for row in rows)
        return tuple(rows)

    def fraction(self,a,c,shells,rounds):
        lower=0
        cl,ch=self.scale
        for i in range(rounds):
            # A conditional upper cut on the unknown enclosed mass tightens the comparison.
            cutoff=S if i<3 else min(S,lower+S//200)
            xl=cl*lower**2//S**2
            xh=ceil(ch*cutoff**2,S**2)
            W=v.envelope(a,c,shells,xl,xh)
            if W is None:
                return None
            right=cutoff
            while right-lower>1:
                m=(lower+right)//2
                if ch*W*m**3 < (S-m)*S**4:
                    lower=m
                else:
                    right=m
        return lower

    def check(self,a,c,lo,hi,config,steps):
        radial,n,rounds=config
        assert 0<a<c<=S//2 and 0<=lo and (hi is None or hi>lo)
        assert radial>=12 and rounds>=1 and steps>=0
        layers=self.layers(hi,n)
        frac=self.fraction(a,c,layers,rounds)
        if frac is None:
            return None,0,0
        n,gap=v.core(a,c,frac,self.scale,self.pB,self.E+lo,self.alpha,radial,steps)
        return n,gap,frac

def verify_partition(rows):
    # Every rectangle is closed. The interiors must partition the full semi-infinite strip.
    events={}
    for i,(a,c,lo,hi) in enumerate(rows):
        assert GOAL<=a<c<=S//2 and 0<=lo and (hi is None or lo<hi)
        events.setdefault(a,[]).append((1,i))
        events.setdefault(c,[]).append((-1,i))
    keys=sorted(events)
    assert keys[0]==GOAL and keys[-1]==S//2
    active=set()
    for z in keys:
        for sign,i in events[z]:
            if sign<0:
                active.remove(i)
            else:
                assert i not in active
                active.add(i)
        if z==S//2:
            assert not active
            continue
        cursor=Q(0)
        for i in sorted(active,key=lambda i:rows[i][2]):
            _,_,l,h=rows[i]
            assert l==cursor
            cursor=h
        assert cursor is None

def verify_item(item,first,min_mass):
    case=Case(**item["parameters"])
    assert case.L>=min_mass and case.t>=first
    assert str(case.pA)==item["pressure_left"] and str(case.pB)==item["pressure_right"]
    assert str(case.E)==item["energy_floor"]
    rows=[]
    gaps=[]
    for a,c,g,h,config,steps,excess,fraction in item["rectangles"]:
        a,c,l=int(a),int(c),Q(g)
        h=None if h is None else Q(h)
        rows.append((a,c,l,h))
        assert int(excess)>0 and 0<int(fraction)<=S
        assert case.check(a,c,l,h,config,steps)==(steps,int(excess),int(fraction))
        gaps.append(int(excess))
    verify_partition(rows)
    return dict(parameters=item["parameters"],rectangles=len(rows),minimum_gap=str(min(gaps)),
                largest_pass=max(r[5] for r in item["rectangles"]))

def verify(doc,bridge_file):
    bridge=json.loads(bridge_file.read_bytes())
    assert doc["bridge_sha256"]==b.digest(bridge_file)
    assert doc["checker_sha256"]==b.digest(Path(__file__))
    assert doc["scale"]==str(S)
    first,min_mass=Q(bridge["first"]),Q(bridge["mass"])
    assert bridge["checker_sha256"]==b.digest(HERE/"bridge.py")
    assert bridge["common_sha256"]==b.BASE_HASH
    assert doc["families"]
    for family in doc["families"]:
        cursor=Q(family["start"])
        assert family["ranges"]
        for item in family["ranges"]:
            r=verify_item(item,first,min_mass)
            p=r["parameters"]
            assert Q(p["t"])==cursor and Q(p["mass"])==Q(family["mass"])
            assert Q(p["cap"])==Q(family["cap"])
            cursor=Q(p["end"])
            print(json.dumps(r,sort_keys=True),flush=True)
        assert cursor==2

def main():
    load(Path(sys.argv[1]))
    bridge_file=Path(sys.argv[2])
    for f in sys.argv[3:]:
        verify(json.loads(Path(f).read_bytes()),bridge_file)
    assert len(sys.argv)>3

if __name__=="__main__":
    main()
