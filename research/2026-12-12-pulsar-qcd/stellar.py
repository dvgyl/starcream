"""Generate compact witnesses for the pressure band using only integer bounds."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import json, hashlib, subprocess, ctypes as ct, sys, os
from math import isqrt
from bisect import bisect_right
ROOT=Path(__file__).resolve().parents[2]
DATA=ROOT/'experiments/attack_qcd_phase_boundary/inputs'
CRUST=ROOT/'starcream/qcd/hebeler.csv'
S=int(os.getenv('GRID','10000000000000'))
Q=1000
def fl(x):return x.numerator//x.denominator
def ce(x):return -fl(-x)
def lo(x):return fl(S*x)
def hi(x):return ce(S*x)
def loghi(x):
    assert x>=1
    u=(x-1)/(x+1)
    return 2*u+2*u**3/(3*(1-u*u))
def filehash(p):return hashlib.sha256(p.read_bytes()).hexdigest()
hashes={p.name:filehash(p) for p in (CRUST,DATA/'eft_low.dat',DATA/'eft_high.dat')}
for k in ['eft_low.dat','eft_high.dat']:
    assert hashes[k]==json.loads((DATA/'sources.json').read_text())[k]['sha256']
def pressure(k):
    a=[tuple(map(F,s.split()[:2])) for s in (DATA/k).read_text().splitlines()]
    x=F('.176')
    j=bisect_right([n for n,p in a],x)
    h,k=a[j-1];l,r=a[j]
    b=[(F('1.1'),k+(r-k)*(x-h)/(l-h))]+[(n*F(25,4),p) for n,p in a[j:]]
    return list(zip(*b))
(XK,L),(X2,U)=map(pressure,['eft_low.dat','eft_high.dat'])
assert XK==X2 and XK[-1]==2
n0=F('1.1')
def at(u,n):
    k=min(len(XK)-2,bisect_right(XK,n)-1)
    return u[k]+(u[k+1]-u[k])*(n-XK[k])/(XK[k+1]-XK[k])
def knots(a,b):
    return [a]+[n for n in XK if a<n<b]+[b]
assert all(0<U[i+1]-U[i]<28*(XK[i+1]-XK[i]) and 0<L[i+1]-L[i] and U[i]>L[i] for i in range(len(XK)-1))
cr=[tuple(map(F,s.split(',')[:3])) for s in CRUST.read_text().splitlines()[1:]]
cr=[(p,e) for n,p,e in cr if n!=F('.00625')]
(p1,e1),(p2,e2)=cr[:2]
cr=[(F(0),e1-p1*(e2-e1)/(p2-p1))]+cr
assert all(p<q and e<f for (p,e),(q,f) in zip(cr,cr[1:]))
def anchor(variable):
    return (L[0],F(165)) if variable else (F('2.163'),F('167.8'))
def band(a,variable):
    # For a variable anchor use L at n0, even if the actual anchor pressure is higher.
    p0,e0=anchor(variable)
    K=knots(n0,a)
    v=lo(e0/n0)
    rows=[]
    for i,n in enumerate(K):
        p=max(p0,at(L,n))
        e=F(v,S)*n
        rows.append((n,p,e,(e+p)/n))
        if n<a:
            b=K[i+1]
            # A line times 1/n^2 is convex or concave. The left rectangle is safe by monotonicity of P.
            v+=lo(p*(1/n-1/b))
    return rows
def low_crust():
    # Verify the two low-pressure ceilings on each interpolated segment.
    for (p,e),(q,f) in zip(cr,cr[1:]):
        a=(q-p)/(f-e); b=p-a*e
        x=min(f,max(e,3200*a))
        assert a*x+b<=F('.01')+(x/80)**2
        x=min(f,max(e,-4*b/a))
        assert (a*x+b)**3<=F('.0058')**3*x**4
low_crust()
def xmass(m):
    # pi > 3.141592653589793238462643383279, by Machin's identity.
    def atan(x,n):return sum((-1)**i*F(1,(2*i+1)*x**(2*i+1)) for i in range(n))
    pi=16*atan(5,26)-4*atan(239,9)
    c=299792458
    return lo(4*pi*F('6.67430e-11')*F('1.602176634e38')/c**4*(F('1.3271244e17')/c**2*m)**2*Q)
def root4(x):
    return isqrt(isqrt(fl(x)))
def low_layer(var,sub):
    out=[]
    def add(p,q,h,d,j):
        out.append((lo(p/Q),hi(q/Q),hi(h),lo(d),lo(j/Q),-1))
    if var:
        k=F('.0058'); t=U[0]
        N=30*sub
        a=F(root4(k**3*t*S**4)+1,S)
        for i in range(N):
            p=t*F(i,N)**4;q=t*F(i+1,N)**4
            e=F(isqrt(fl(6400*max(0,p-F('.01'))*S**2)),S)
            h=4*a/N
            if e>0:h=min(h,(q-p)/(e+p))
            add(p,q,h,F(0),(q-p)/(1+a*F(i+1,N)))
    else:
        for (p,e),(q,f) in zip(cr,cr[1:]):
            for i in range(sub):
                l=p+(q-p)*i/sub; r=p+(q-p)*(i+1)/sub
                g=e+(f-e)*i/sub; k=e+(f-e)*(i+1)/sub
                add(l,r,(r-l)/(g+l),(r-l)/(k+r),(r-l)*g/(g+r))
    return tuple(out)
low_layer=lru_cache(None)(low_layer)
@lru_cache(None)
def cells(a,b,variable,sub,gap,alpha,upper_only=False):
    lines=band(a,variable)
    if upper_only:
        assert not variable and gap is None
        p0,e0=anchor(False)
        mu0=(p0+e0)/n0
        lines=[(n0,p0,e0,mu0),(a,p0,mu0*a-p0,mu0)]
    EA=lines[-1][2]
    pa=at(U,a);pb=at(U,b)
    EB=EA+alpha*(pb-pa)
    eh=EA+gap if gap is not None else None
    pc=U[0] if variable else anchor(False)[0]
    out=list(low_layer(variable,sub))
    def cell(p,q,e,bu):
        assert e>0
        f=EB+gap if gap!=None else None
        out.append((lo(p/Q),hi(q/Q),hi((q-p)/(e+p)),lo((q-p)/(f+q)) if f else 0,
                    lo((q-p)*e/(e+q)/Q),bu))
    # A subset of supporting lines is enough. All values remain rational.
    lines=lines[::max(1,len(lines)//24)]+[lines[-1]]
    cuts=knots(n0,a)
    us=[at(U,n) for n in cuts]
    hplus=(pb-pa)/(EA+pa)
    N=ce((pa-pc)*sub*3)
    for i in range(N):
        p=pc+(pa-pc)*i/N;q=pc+(pa-pc)*(i+1)/N
        n=cuts[max(0,bisect_right(us,p)-1)]
        bu=-1
        if eh:
            candidates=[(pj,mu) for _,pj,_,mu in lines if pj<p]
            if candidates:
                n=max(n,max(a*(p-pj)/(eh+p-a*mu) for pj,mu in candidates))
            mu0=anchor(variable)
            base=(mu0[0]+mu0[1])*a/n0+p-mu0[0]
            den=max([base]+[a*mu+p-pj for pj,mu in candidates])
            bu=hi(hplus+loghi((eh+pa)/den))
        e=max(n*mu-pj for _,pj,_,mu in lines)
        cell(p,q,e,bu)
    T=ce((pb-pa)*sub*3)
    for i in range(T):
        p=pa+(pb-pa)*i/T;q=pa+(pb-pa)*(i+1)/T
        cell(p,q,EA+alpha*(p-pa),hi(hplus) if eh else -1)
    # The envelope uses true widths only for h,d,j. The W derivative uses an upper width.
    return EB,pb,out[::-1]
I=ct.c_int64
def engine():
    path=Path(f'.tmp/proof{S}.dylib')
    if not path.exists() or path.stat().st_mtime<Path('engine.cpp').stat().st_mtime:
        subprocess.run(['clang++','-std=c++17','-O3','-ftrapv','-DSCALE='+str(S),'-dynamiclib','engine.cpp','-o',str(path)],check=True)
    lib=ct.CDLL(str(path.absolute()))
    lib.prove.argtypes=[I]*6+[ct.POINTER(I)]+[ct.c_int]*4+[I,ct.POINTER(I)]
    lib.prove.restype=ct.c_int
    return lib.prove
engine=lru_cache(None)(engine)
def setup(a,b,m,q,var=False,g0='0',g1=None,sub=4,n=80,passes=120,steps=7,start='.43',upper_only=False):
    a,b,m,q,g0,start=map(F,(a,b,m,q,g0,start))
    alpha=1/q
    assert m>=F('1.949') and alpha<5 and n<=400
    e,p,T=cells(a,b,var,sub,F(g1) if g1 else None,alpha,upper_only)
    arr=(I*(6*len(T)))(*(x for row in T for x in row))
    params=[xmass(m),lo(p/Q),lo((e+g0)/Q),lo(alpha),arr,len(T),n,passes,steps,lo(start)]
    func=engine()
    def test(l,r):
        buf=(I*2)()
        chk=func(l,r,*params,buf)
        return chk,buf[0],buf[1]
    return test
def cover(test,l,r,limit=24):
    k,v,d=test(l,r)
    if k:
        return [[l,r,k,v,d]]
    if not limit:raise ValueError((l/S,r/S,v/S))
    m=(l+r)//2
    return cover(test,l,m,limit-1)+cover(test,m,r,limit-1)
