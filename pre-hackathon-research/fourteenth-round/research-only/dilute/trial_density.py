"""Verify dilute stars with rational polynomial bounds on the pressure."""
from fractions import Fraction as Q
from math import comb, isqrt, lcm
from itertools import zip_longest
from hashlib import sha256
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions.")

# These are coefficients in the Chebyshev basis at 2t-1.
CHEB = [3691037104358952, -3286024021919106, 1567392852610606, -754483442844376, 363357752498479, -175023065694340, 84311794723231, -40615796213393, 19566269663307, -9425934571430, 4540907399695, -2187569931808, 1053857529264, -507694289056, 244581119271, -117826713403, 56762919908, -27345494625, 13173673713, -6346409244, 3057378963, -1472890680, 709564279, -341832260, 164677478, -79333298, 38218694, -18411744, 8869580, -4272422, 2057159, -988840, 471778, -217767, 85143]
B = 10**16
def scale(a,n):
    return [x*n for x in a]

def add(a,b):
    return [x+y for x,y in zip_longest(a,b,fillvalue=0)]

def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c

def shape():
    v0,v1=[1],[-1,2]
    out=[0]
    for n in CHEB:
        out=add(out,scale(v0,n))
        v0,v1=v1,add(mul([-2,4],v1),scale(v0,-1))
    return mul(out,[1,-1])

def subdivide(b):
    # Integer de Casteljau steps at 1/2. Both child arrays have the same denominator.
    n=len(b)-1
    lo,hi=[],[]
    while b:
        shift=len(b)-1
        lo.append(b[0]<<shift)
        hi.append(b[-1]<<shift)
        b=[x+y for x,y in zip(b,b[1:])]
    return lo,list(reversed(hi))

def positive(a):
    n=len(a)-1
    k=[comb(n,i) for i in range(n+1)]
    denom=lcm(*k)
    scaled=[ai*(denom//ki) for ai,ki in zip(a,k)]
    b=[sum(comb(j,i)*scaled[i] for i in range(j+1)) for j in range(n+1)]
    def check(v,h):
        assert h<=24 and v[0]>0 and v[-1]>0
        if min(v)>0:
            return [h]
        lo,hi=subdivide(v)
        return check(lo,h+1)+check(hi,h+1)
    levels=check(b,0)
    return dict(degree=n,parts=len(levels),max_depth=max(levels))

def unit_mass():
    def arc(n):
        lo=sum(Q((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(30))
        return lo,lo+Q(1,61*n**61)
    l,h=arc(5)
    a,b=arc(239)
    c=299792458
    scale=Q("6.67430e-11")*Q("1.602176634e38")/c**4*(Q("1.3271244e20")/(1000*c*c))**2
    return (64*l-16*b)*scale,(64*h-16*a)*scale

def root_interval(lo,hi):
    f=10**12
    def out(n):
        return f"{n//f}.{n%f:012}"
    return [out(isqrt((lo*f*f)//1)),out(isqrt((hi*f*f)//1)+1)]

def pressure(Z,D,rho):
    A=shape()
    dA=[i*v for i,v in enumerate(A)][1:]
    assert sum(A)==0 and 0<A[0]<2*B
    derivative=positive(scale(dA,-1))
    cube=mul(A,mul(A,A))
    G=lcm(*(2*i+3 for i in range(len(cube))))
    F=[v*(G//(2*i+3)) for i,v in enumerate(cube)]
    I=Q(sum(F),B**3*G)
    assert I>2*Z*Q(A[0],B)**3/3
    assert D**3*I*rho<=1
    z,zn=Z.as_integer_ratio()
    d,dn=D.as_integer_ratio()
    left=scale(mul(dA,add([zn*sum(F)],[0]+scale(F,-2*z))),-8*d*dn*zn*B)
    right=mul(add([zn*dn*B],scale(A,z*d)),
              add(scale(F,zn*dn*B),scale(mul(A,cube),z*d*G)))
    proof=positive(add(left,scale(right,-1)))
    xl,xh=unit_mass()
    rows=[]
    for k in map(Q,[".008",".0081",".0082",".00825",".0083",".0085"]):
        X=rho*k**3
        ec=Z**3/(X*I)
        ecenter=ec*Q(A[0],B)**3
        pcenter=D*Z*ec*Q(A[0],B)**4
        assert 0<ecenter<1 and 0<pcenter<Q(".01")
        # The continuation from the central density to the anchor has pressure 3 at energy 165.
        assert Q(3,1)/(165**2-ecenter**2)<=Q(1,6400)
        assert Q(3)**3<=k**3*165**4
        assert Q(4,3)*D*Z*Q(A[0],B) < Q(1,3)
        assert Q(330,6400) < Q(1,3)
        sun=Q("1.3271244e20")/(1000*299792458**2)
        rows.append(dict(k=str(k),mass=root_interval(X/xh,X/xl),energy_upper=str(ecenter),
                         pressure_upper=str(pcenter),compactness=str(Z),
                         radius_km=root_interval(X*sun**2/(Z**2*xh),X*sun**2/(Z**2*xl))))
    return dict(X_over_k_cubed=str(rho),D=str(D),Z=str(Z),integral=str(I),
                derivative=derivative,pressure=proof,models=rows)
def extension(root):
    folder=root/"experiments/attack_qcd_phase_boundary/inputs"
    files={"eft_high.dat":"d1ff4a28f85969faa2f9d69a6359eff4303220b49b93def750278080c9380a49",
           "eft_low.dat":"99a394e2a3bb45ed534063436b18926459d342679394918546e9708d182add01"}
    data=[]
    for name,digest in files.items():
        f=folder/name
        assert sha256(f.read_bytes()).hexdigest()==digest
        nodes=[tuple(map(Q,s.split()[:2])) for s in f.read_text().splitlines() if s.strip()]
        n0=Q(".176")
        (a,p),(b,q)=next((x,y) for x,y in zip(nodes,nodes[1:]) if x[0]<=n0<y[0])
        data.append([(n0,p+(q-p)*(n0-a)/(b-a))]+[(n,y) for n,y in nodes if n>n0])
    high,low=data
    assert len(high)==len(low) and low[-1][0]==Q(".32")
    assert low[0][1] < 3 < high[0][1]
    assert all(n==m and max(3,p)<=q for (n,p),(m,q) in zip(low,high))
    slopes=[]
    for (n,p),(m,q) in zip(low,low[1:]):
        assert n<m and p<q
        slopes.append((q-p)/(m-n))
    assert max(slopes)*3 < 168/n0
    return dict(files=files,segments=len(slopes),maximum_lower_band_slope=str(max(slopes)),
                minimum_chemical_potential=str(168/n0),anchor=["0.176","165","3"])

def main():
    cases=[("1e-9",".85431649","260.6896"),(".0001",".856","259")]
    record=dict(trials=[pressure(*map(Q,row)) for row in cases],shape=CHEB,denominator=B,
                extension=extension(Path(sys.argv[1])))
    print(json.dumps(record,indent=2,sort_keys=True))
if __name__=="__main__":
    main()
