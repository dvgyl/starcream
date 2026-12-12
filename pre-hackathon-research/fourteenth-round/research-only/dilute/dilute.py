"""Check a dimensionless mass bound for low compactness. Use only integer arithmetic."""
from fractions import Fraction as Q
from math import isqrt
from hashlib import sha256
import json

if not __debug__:
    raise RuntimeError("Enable assertions.")

S=10**36
RHO=Q("260.69")
RATIO=Q("1.5")

def cube_upper(v):
    n=1<<((v.bit_length()+2)//3)
    while True:
        u=(2*n+v//(n*n))//3
        if u>=n:
            n+=n**3<v
            assert (n-1)**3<v<=n**3
            return n
        n=u

def fourth(n):
    return isqrt(isqrt(n))

def ceiling(a,b):
    assert b>0
    return -(-a//b)

def coefficient():
    f=3*(1+fourth((S**4/RHO)//1))
    assert (Q(f,S))**4*RHO>=81
    return f

def grid(N):
    t=[S*(20*i**3*N**3-45*i**4*N*N+36*i**5*N-10*i**6)//N**6 for i in range(N+1)]
    assert t[0]==0 and t[-1]==S and all(a<b for a,b in zip(t,t[1:]))
    return t

def advance(t,Y,f):
    assert len(Y)==len(t) and Y[0]==0 and Y[-1]==S
    assert all(a<b for a,b in zip(Y,Y[1:]))
    p=0
    V=[0]*len(t)
    for j in range(len(t)-1,0,-1):
        l,r=t[j-1:j+1]
        v,w=Y[j-1:j+1]
        radius=cube_upper(w*S*S)
        line=p+(r-l)*r*S**3//radius**4
        yl=ceiling(v*(2*l+r)+w*(l+2*r),3*(l+r))
        average=cube_upper(yl*S*S)
        improved=p+(r-l)*(r+l)*S**3//(2*average**4)
        h,k=fourth(line*S**3),fourth(p*S**3)
        V[j]=ceiling(4*(r-l)*f*S*S,(h+k)*(h*h+k*k))
        p=max(line,improved)
    assert Q(p,S)**3*(3*RATIO/RHO)**4<=Q(f,S)**4
    for j in range(1,len(t)):
        V[j]+=V[j-1]
    return V,p

def search(N,steps=48):
    t=grid(N)
    f=coefficient()
    y=list(t)
    for n in range(1,steps+1):
        v,p=advance(t,y,f)
        ratio=max(ceiling(a*S,b) for a,b in zip(v[1:],y[1:]))
        if ratio<S:
            break
        y=[a*S//v[-1] for a in v]
    return y,v,n,p,ratio

def main():
    N=12000
    y,v,n,p,r=search(N)
    assert r<S and all(a<b for a,b in zip(v[1:],y[1:]))
    print(json.dumps(dict(cells=N,steps=n,scale=str(S),X_over_k_cubed=str(RHO),
                          compactness_cube_over_energy_k_cubed=str(RATIO),
                          max_volume_ratio_numerator=str(r),central_pressure_numerator=str(p),
                          trial_sha256=sha256(json.dumps(y,separators=(",",":")).encode()).hexdigest()),
                     indent=2,sort_keys=True))
if __name__=="__main__":
    main()
