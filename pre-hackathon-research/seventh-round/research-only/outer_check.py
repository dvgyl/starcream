"""Check upper mass limits with a family of outer pressure laws. Run with -IB."""
import csv
import json
import sys
from bisect import bisect_left
from fractions import Fraction as Q
from functools import cache
from importlib.util import module_from_spec, spec_from_file_location
from math import isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions.")
HERE=Path(__file__).resolve().parent
spec=spec_from_file_location("stellar_base", HERE/"check.py")
v=module_from_spec(spec)
spec.loader.exec_module(v)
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

def hlower(p):
    return isqrt(p.numerator*S**2//p.denominator)
def quarter(p):
    return rt4(p.numerator*S**4//p.denominator)
def allowed(root,km=Q('.0058'),ec=Q('165')):
    paths=[root/p for p in v.FILES]
    tables={}
    for name in ['soft','stiff']:
        table=[(Q(row['p_'+name]),Q(row['e_'+name])) for row in csv.DictReader(paths[0].open()) if Q(row['n_over_nsat'])!=Q('.00625')]
        tables[name]=table
    for name,path in zip(['K-high','K-low'],paths[1:]):
        tables[name]=[(Q(x[1]),Q(x[2])) for x in (l.split() for l in path.read_text().splitlines()) if x]
    bent=[tables['soft'][0]]
    for (p,e),(q,f) in zip(tables['soft'],tables['soft'][1:]):
        if p>=Q('.0001') and q<=Q('.4054'):
            bent.append(((p+q)/2,e+Q(3,2)*(q-p)+(f-e-3*(q-p))/8))
        bent.append((q,f))
    tables['bent']=bent
    tests=[]
    for label,rows in tables.items():
        (p,e),(q,f)=rows[:2]
        rows.insert(0,(Q(0),e-p*(f-e)/(q-p)))
        assert rows[0][1]>0
        vals=[]
        for (p,e),(q,f) in zip(rows,rows[1:]):
            if e>=ec:break
            assert p<q and e<f
            a=(f-e)/(q-p)
            c=e-a*p
            top=min(q,(ec-c)/a)
            h=max(p,min(top,3*c/a))
            k=(h**3/(a*h+c)**4)
            pcrit=max(p,min(top,(3200/a-c)/a))
            d=Q('.01')+((a*pcrit+c)/80)**2-pcrit
            assert k<=km**3 and d>=0
            vals.append((k,d))
        assert rows[-1][1] >= ec
        tests.append(dict(profile=label, segments=len(vals),
                          maximum_p_cubed_over_energy_fourth=str(max(x[0] for x in vals)),
                          minimum_quadratic_margin=str(min(x[1] for x in vals))))
    return tests

@cache
def unknown(km,ec,pa,N):
    u=[]
    assert pa<=4 and ec>=165
    assert (pa/km)**3<ec**4 and 6400*(pa-Q('.01'))<ec**2
    factor=4*(quarter(km**3*pa)+1)
    for i in range(1,N+1):
        p=pa*Q(i-1,N)**4
        q=pa*Q(i,N)**4
        maxh=ceil(factor,N)
        if p>=Q('.01'):
            maxh=min(maxh,ceil(hlower(q-Q('.01'))+1-hlower(p-Q('.01')),40))
        minj=dn((q-p)/(1+Q(quarter(km**3*q)+1,S)))
        u.append((dn(p),up(q),up(q-p),maxh,0,minj,None))
    return u

class Star:
    def __init__(self,t,end,m,goal):
        cap, P, E, km = '1/3', '3.6', '165', '.0058'
        N, d, n, s, r = 160, 32, 96, 3, 5
        self.t=Q(t)
        self.end=Q(end)
        assert Q('1.1') < self.t < self.end <= 2
        self.L=Q(m);self.alpha=1/Q(cap)
        self.P=Q(P);self.E=Q(E);self.km=Q(km)
        self.N=N;self.d=d;self.n=n;self.s=s;self.r=r;self.goal=dn(Q(goal))
        self.scale=factors(self.L)
        self.nl=self.t*v.SAT;self.nh=self.end*v.SAT
        self.pl=v.edge(v.upper,self.nl);self.ph=v.edge(v.upper,self.nh)
        self.el=self.E*self.nl/v.N0
        self.eh=self.el+self.alpha*(self.ph-self.pl)
        self.nodes=[(self.P,self.E)]
        for i in range(d):
            n=v.N0+(self.nl-v.N0)*(i+1)/d
            p=v.edge(v.upper,n)
            if p>self.P:
                self.nodes.append((p,self.E*n/v.N0))
        if self.end>self.t:
            g=[self.nl]+[n for n in v.ns if self.nl<n<self.nh]+[self.nh]
            for n1,n2 in zip(g,g[1:]):
                assert self.E*(n2-n1)/v.N0>=self.alpha*(v.edge(v.upper,n2)-v.edge(v.upper,n1))
            self.nodes.append((self.ph,self.eh))
        self.levels=[(up(p),dn(e)) for p,e in self.nodes]
        self.inner=[]
        for (p,e),(q,f) in zip(self.nodes,self.nodes[1:]):
            cnt=-((p-q)*4*s//1)
            for j in range(cnt):
                a=p+(q-p)*j/cnt
                b=p+(q-p)*(j+1)/cnt
                self.inner.append(v.slab(a,b,e,None))
        edge=unknown(self.km,self.E,self.P,N)
        self.slabs=self.inner[::-1]+[row[:7] for row in edge[::-1]]
        assert self.nodes[-1] == (self.ph,self.eh)
        assert 1 < self.goal < S//2
    def high(self,a,b,it=64):
        vv=v.mass_fraction(a,b,self.slabs,self.scale,self.r)
        if vv is None:return None,0,0
        num,delta=v.core(a,b,vv,self.scale,self.ph,self.eh,self.alpha,self.n,it)
        return num,delta,vv
def reduced_levels(c):
    # Pressure-density lower bounds with nonincreasing ratio to P.
    # Before p_A the power law gives e/p >= (K^3 p_A)^(-1/4).
    slope=S*S//(1+quarter(c.km**3*c.P))
    edges=[]
    for j,(p,e) in enumerate(c.levels):
        edges.append((p,e,slope))
        if j+1<len(c.levels):
            slope=min(slope,e*S//c.levels[j+1][0])
    return edges

def mass_check(c,a,b,L,U=None,N=128,times=30):
    xs=factors(L)[0]
    coeff=3*(1+rt4(int(c.km**3*S**5/xs)))
    maxconst=ceil(3*b**3,xs*dn(c.E))
    xu=factors(U)[1] if U is not None else None
    t=coordinates(N)
    edges=reduced_levels(c)
    ps=[e[0] for e in edges]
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
            assert (radius-1)**3 < w[i]*S**2 <= radius**3
            den=radius*S-2*a*ml
            if den<=0:return it,'horizon',-den
            slope=(ml*S**5//radius**3+a*p*S)//den
            inner=p+dt*slope//S
            ra,rb=rt4(inner*S**3),rt4(p*S**3)
            inc=ceil(4*dt*coeff*S**2,(ra+rb)*(ra*ra+rb*rb))
            correction=max(0,maxconst-coeff*S**3//(ra+1)**3)
            inc+=ceil(dt*correction,S)
            if p>0 and a>0:
                extra=max(maxconst,ceil(3*S**3,135*a*p),ceil(3*b*S,75*isqrt(xs*p)))
                inc=min(inc,ceil(dt*extra,S))
                pc=p*a**4//(xs*S**3)
                index=bisect_left(ps,pc)-1
                if index>=0:
                    _,eq,lam=edges[index]
                    e=min(eq,lam*pc//S)
                    inc=min(inc,ceil(3*b**3*dt,xs*e*S))
            if xu is not None:
                phys=p*a**4//(xu*S**3)
                if phys<=ps[-1]:
                    crossing=min(crossing,a*ml//radius)
                index=bisect_left(ps,phys)-1
                if index>=0:
                    inc=min(inc,ceil(3*b**3*dt,xs*edges[index][1]*S))
            volume[i]=inc
            p=inner
        if crossing>=c.goal and xu is not None:return it,'bridge',crossing
        if sum(volume)<S:return it,'volume',S-sum(volume)
        stable=True
        for i in range(1,N+1):
            y+=volume[i]
            if w[i]>y:
                w[i]=y
                stable=False
        if not stable:continue
        break
    return None, None, None



def validate_formulas():
    # These exact checks establish the secondary pressure bound for all energies.
    k=Q(".0058")
    left=Q(".015")
    right=Q(75,135)**2
    assert k**3*135**4*left <= 1
    assert left < right
    assert all(6400*(p-Q(".01")) >= (135*p)**2 for p in (left,right))
    assert 6400*(right-Q(".01")) >= 75**2*right
    assert k**3*165**4 >= Q("3.6")**3

def verify(item):
    c=Star(**item["params"])
    assert item["pressure"] == str(c.ph) and item["energy"] == str(c.eh)
    assert item["mass_cells"] == 100
    H=sum(row[3] for row in c.slabs)
    assert H == int(item["H"]) and H < S
    bridge=dn((Q(1)-Q(2,5)/(1-Q(H,16*S))**64)/2)
    assert int(item["bridge"]) == bridge >= c.goal
    cursor=0
    volumes=[]
    crossings=[]
    horizons=0
    for lo,hi,parts in item["total"]:
        a,b=int(lo),int(hi)
        assert cursor == a < b <= 3*S//10 and parts
        mass=c.L
        for row in parts:
            lower,upper,k,result,bound=row
            assert mass is not None and Q(lower) == mass and k > 0
            cutoff=None if upper is None else Q(upper)
            assert cutoff is None or cutoff > mass
            actual=mass_check(c,a,b,mass,cutoff,N=100,times=k)
            assert actual == (k,result,int(bound))
            if result=="volume":
                assert int(bound)>0
                volumes.append(int(bound))
            elif result=="bridge":
                assert cutoff is not None and int(bound)>=c.goal
                crossings.append(int(bound))
            else:
                assert result=="horizon" and int(bound)>=0
                horizons+=1
            mass=cutoff
        assert mass is None
        cursor=b
    assert cursor == 3*S//10
    cursor=c.goal
    margins=[]
    for lo,hi,k,gap,ratio in item["core"]:
        a,b=int(lo),int(hi)
        assert cursor == a < b <= S//2 and k>=0
        assert 0 < int(ratio) <= S and int(gap)>0
        assert c.high(a,b,k) == (k,int(gap),int(ratio))
        margins.append(int(gap))
        cursor=b
    assert cursor == S//2
    return dict(first=str(c.t),last=str(c.end),mass=str(c.L),H=str(H),
                total=len(item["total"]),core=len(margins),max_passes=max(r[2] for r in item["core"]),
                volume_contradictions=len(volumes),crossings=len(crossings),horizon=horizons,
                minimum_volume_excess=str(min(volumes)), minimum_core_excess=str(min(margins)),
                minimum_crossing=str(min(crossings)),analytic_bridge=str(bridge))

def main():
    if len(sys.argv) != 3:
        raise SystemExit("Use python3 -IB outer_check.py REPOSITORY RECORD.json")
    root=Path(sys.argv[1])
    v.read(root)
    doc=json.loads(Path(sys.argv[2]).read_bytes())
    assert doc["checker_sha256"]==v.digest(Path(__file__))
    assert doc["common_sha256"]==v.digest(HERE/"check.py")
    assert doc["scale"]==str(S) and doc["files"]==v.FILES
    validate_formulas()
    assert allowed(root)==doc["examples"]
    assert doc["families"]
    for family in doc["families"]:
        current=Q(family["first"])
        for item in family["ranges"]:
            params=item["params"]
            assert Q(params["t"])==current
            assert Q(params["m"])==Q(family["mass"])
            current=Q(params["end"])
            print(json.dumps(verify(item),sort_keys=True),flush=True)
        assert current==2

if __name__=="__main__":
    main()
