"""Recheck the two dilute limits with different expansions and a second integer grid."""
import json
import sys
from fractions import Fraction as F
from math import comb, isqrt, lcm
from pathlib import Path
from hashlib import sha256

if not __debug__:
    raise RuntimeError("Enable assertions.")

def add(*arrays):
    z=[0]*max(map(len,arrays))
    for row in arrays:
        for i,v in enumerate(row):
            z[i]+=v
    return z

def product(*arrays):
    z=[1]
    for row in arrays:
        a=[0]*(len(z)+len(row)-1)
        for j,y in enumerate(row):
            for i,x in enumerate(z):
                a[i+j]+=x*y
        z=a
    return z

def signs(v):
    # Substitute the two half-intervals. Map each unit interval to the positive axis.
    den=lcm(*(x.denominator for x in v))
    n=len(v)-1
    c=[int(x*den)*2**(n-i) for i,x in enumerate(v)]
    for start in [0,1]:
        p=[0]
        for t in c[::-1]:
            p=add(product(p,[start,1]),[t])
        for j in range(n+1):
            a=sum(p[i]*comb(n-i,j-i) for i in range(j+1))
            assert a>0
    return 2*(n+1)

def cgs():
    # atan(1/2)+atan(1/3)=pi/4.
    def bound(j):
        return 16*sum(F((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(j) for n in (2,3))
    light=299792458
    grav=F("6.67430e-11")*F("1.602176634e38")/light**4
    s=F("1.3271244e20")/(1000*light**2)
    return bound(74)*grav*s*s,bound(75)*grav*s*s,s

def check_trial(file,root):
    r=json.loads(file.read_text())
    # Expand cos(2 n theta) in powers of t=cos(theta)^2.
    a=[F(0)]*(len(r["shape"])+1)
    for n,b in enumerate(r["shape"]):
        coeff=F(b,r["denominator"])
        for i in range(n+1):
            factor=coeff*comb(2*n,2*i)*(-1)**(n-i)
            for j in range(n-i+2):
                a[i+j]+=factor*comb(n-i+1,j)*(-1)**j
    neg=[-i*x for i,x in enumerate(a) if i]
    hsign=signs(neg)
    assert a[0]>0 and sum(a)==0
    j=[v/(2*i+3) for i,v in enumerate(product(a,a,a))]
    I=sum(j)
    xl,xu,sun=cgs()
    rows=[]
    for entry in r["trials"]:
        z,d,w=map(F,(entry["Z"],entry["D"],entry["X_over_k_cubed"]))
        assert F(entry["integral"])==I and w*d**3*I<=1 and z>0 and d>0
        A=add([I],product([0,-2*z],j))
        no_horizon=signs(A)
        B=product([8*d],neg,A)
        C=product([-1],add([1],product([z*d],a)),add(j,product([z*d],a,a,a,a)))
        residual=signs(add(B,C))
        assert 4*d*z*a[0] < 1
        assert len(entry["models"])==6
        for case in entry["models"]:
            k=F(case["k"])
            X=k**3*w
            m,M=map(F,case["mass"])
            r0,r1=map(F,case["radius_km"])
            assert 0<m<M and m*m*xu<=X<=M*M*xl
            assert 0<r0<r1 and r0**2*z*z*xu<=X*sun**2<=r1**2*z*z*xl
            den=z**3/(X*I)
            e=den*a[0]**3
            p=den*d*z*a[0]**4
            assert e==F(case["energy_upper"])<1 and p==F(case["pressure_upper"])<F(".01")
            assert p**3<=k**3*e**4 and 27<=k**3*165**4
            assert 3/(165**2-e**2)<F(1,6400) and F(330,6400)<F(1,3)
        rows.append(dict(Z=str(z),shape_signs=hsign,pressure_signs=residual,
                         horizon_signs=no_horizon,checked_masses=6))
    paths=r["extension"]["files"]
    data=[]
    n0=F(".176")
    for f in ["eft_low.dat","eft_high.dat"]:
        path=root/"experiments/attack_qcd_phase_boundary/inputs"/f
        assert sha256(path.read_bytes()).hexdigest()==paths[f]
        rows_in=[tuple(map(F,line.split()[:2])) for line in path.read_text().splitlines() if line.strip()]
        data.append(rows_in)
    assert len(data[0])==len(data[1])
    count=0
    for i in range(1,len(data[0])):
        (n,l),(m,h)=data[0][i-1:i+1]
        (x,p),(y,q)=data[1][i-1:i+1]
        if m<=n0:
            continue
        assert x==n<m==y and 3<min(p,q) and l<p and h<q
        assert 0<3*(h-l)*n0<168*(m-n)
        if n<=n0:
            assert h<3
        count+=1
    assert count==r["extension"]["segments"] and data[0][-1][0]==F(".32")
    return rows

U=10**44
def root3ceil(n):
    x=2**((n.bit_length()+2)//3)
    while x**3>n:
        x=(2*x+n//(x*x))//3
    assert x**3<=n<(x+1)**3
    return x+1

def power_bound(m):
    # Return a lower bound on the pressure increment using the weighted volume.
    return root3ceil(m*U*U)**4

def check_upper(path):
    r=json.loads(path.read_text())
    n=r["cells"]
    assert n==12000 and r["steps"]==40
    assert F(r["X_over_k_cubed"])==F("260.69")
    assert F(r["compactness_cube_over_energy_k_cubed"])==F(3,2)
    grid=[U-U*(n-i)**4*(n*n+4*i*n+10*i*i)//n**6 for i in range(n+1)]
    assert all(x<y for x,y in zip(grid,grid[1:]))
    Fmax=1+isqrt(isqrt(8100*U**4//26069))
    assert 26069*Fmax**4>=8100*U**4
    v=grid[:]
    for _ in range(40):
        vol=[0]*(n+1)
        assert v[-1]==U and v[0]==0 and all(x<y for x,y in zip(v,v[1:]))
        q=0
        for i in range(n,0,-1):
            l,t=grid[i-1],grid[i]
            D=t-l
            linear=q+D*t*U**3//power_bound(v[i])
            weight=(v[i]-v[i-1])*(2*l+t)//(3*(t+l))
            mean=v[i]-weight
            pbar=q+(t*t-l*l)*U**3//(2*power_bound(mean))
            b=isqrt(isqrt(linear*U**3))
            a=isqrt(isqrt(q*U**3))
            den=b**3+a*b*b+a*a*b+a**3
            vol[i]=1+4*Fmax*D*U**2//den
            q=max(linear,pbar)
        assert F(q,U)**3*F(450,26069)**4 <= F(Fmax,U)**4
        for i in range(n):
            vol[i+1]+=vol[i]
        worst=max(1+U*y//x for x,y in zip(v[1:],vol[1:]))
        if worst<U:
            break
        v=[x*U//vol[-1] for x in vol]
    assert worst<U and all(x>y for x,y in zip(v[1:],vol[1:]))
    assert int(r["max_volume_ratio_numerator"])<int(r["scale"])
    xl,xu,sun=cgs()
    k=F(".008")
    value=F("260.69")*k**3
    lo=isqrt((value*10**24/xu)//1)
    hi=isqrt((value*10**24/xl)//1)+1
    return dict(grid=n,iteration=_+1,max_ratio_numerator=str(worst),scale=str(U),
                upper_mass_at_008_times_1e12=[str(lo),str(hi)])

def main():
    here=Path(__file__).resolve().parent
    trial=check_trial(here/"trial_density.json",Path(sys.argv[1]))
    upper=check_upper(here/"dilute.json")
    print(json.dumps(dict(trial=trial,upper=upper),indent=2,sort_keys=True))

if __name__=="__main__":
    main()
