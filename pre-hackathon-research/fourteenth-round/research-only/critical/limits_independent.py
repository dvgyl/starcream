"""Repeat the variable pressure test with a second arithmetic grid and expansions."""
from bisect import bisect_left
from fractions import Fraction as R
from functools import lru_cache
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from math import isqrt, lcm
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions.")

S=10**34
SAVED=10**24
N=R(22,125)
SAT=R(4,25)
P=R(18,5)
E=R(165)
K=R(169,20000)
GOAL=13*S//100

def digest(f):
    return sha256(f.read_bytes()).hexdigest()

def load(root):
    global q
    f=root/"pre-hackathon-research/seventh-round/research-only/independent.py"
    assert digest(f)=="bde9c39a7568fdc8107173d858a910c506b054bf5695055e26a56676f24ff3c1"
    spec=spec_from_file_location("second",f)
    q=module_from_spec(spec)
    spec.loader.exec_module(q)
    q.load_inputs(root)
    assert (S,SAVED,N,SAT)==(q.B,q.DATA,q.N0,q.NS)

def up(a,d):
    assert d>0
    return 1+(a-1)//d

def hi(x):
    return -((-x*S)//1)

def lo(x):
    return x*S//1

def rad(x,k):
    y=isqrt(x.numerator*S**k//x.denominator)
    return y if k==2 else isqrt(y)

def ceiling_radius(x):
    n=x*S*S
    y=1<<(n.bit_length()//3+1)
    while y**3>n:
        y=(2*y+n//(y*y))//3
    assert y**3<=n<(y+1)**3
    return y+1

def log_bound(ratio):
    assert ratio>=1
    t=(ratio-1)/(ratio+1)
    return 2*(t+t**3/3+t**5/(5*(1-t*t)))

@lru_cache(maxsize=256)
def scales(m):
    return q.powers(m)

def band(n):
    return max(P,q.value(n,2))

def crossing_edges(start):
    n=start*SAT
    table=[(P,E)]
    for i in range(64):
        t=((63-i)*N+(1+i)*n)/64
        x=band(t)
        if x>P:
            table.append((x,E*t/N))
    lower=band(n)
    last=band(2*SAT)
    entry=E*n/N
    for j in range(1,13):
        p=((12-j)*lower+j*last)/12
        table.append((p,entry+R(5,2)*(p-lower)))
    nodes=[n]+[z for z in q.nvec if z>n]
    vals=[E*z/N-R(5,2)*band(z) for z in nodes]
    assert all(v<w for v,w in zip(vals,vals[1:]))
    assert table[-1][0]==last and all(a<c and e<f for (a,e),(c,f) in zip(table,table[1:]))
    h=R(3,200)
    base=4*(1+rad(K**3*h,4))
    base+=up(1+rad(P-R(1,100),2)-rad(h-R(1,100),2),40)
    base+=sum(hi((c-a)/(a+e)) for (a,e),(c,f) in zip(table,table[1:]))
    z=lo((1-R(19,50)/(1-R(base,32*S))**128)/2)
    assert base<S and z>=GOAL
    edges=[]
    slope=R(39)
    for i,(p,e) in enumerate(table):
        if i:
            slope=min(slope,table[i-1][1]/p)
        edges.append((hi(p),lo(e),lo(slope)))
    return edges,z

def cross(edges,grid,a,b,lower,upper,max_steps):
    X=scales(lower)[0]
    Xu=scales(upper)[1] if upper else None
    coef=1+rad(81*K**3*S/X,4)
    limit=up(b**3,55*X*S)
    y=grid[:]
    knots=[x for x,_,_ in edges]
    for step in range(1,max_steps+1):
        p=0
        volume=[]
        z=S
        for j in range(len(y)-1,0,-1):
            l,r=grid[j-1:j+1]
            d=r-l
            w=ceiling_radius(y[j])
            den=w*S-2*l*a
            if den<=0:
                return step,"horizon",-den
            left=p+d*(r*S**4+a*p*w**3)//(w**3*den)
            x0=isqrt(isqrt(p*S**3))
            x1=isqrt(isqrt(left*S**3))
            inc=up(4*d*coef*S**2,x0**3+x0*x0*x1+x0*x1*x1+x1**3)
            inc+=up(d*max(0,limit-coef*S**3//(x1+1)**3),S)
            if p>0:
                inc=min(inc,max(up(limit*d,S),up(3*S*S*d,100*a*p),
                                up(b*d,25*isqrt(X*p))))
                ref=p*a**4//(X*S**3)
                i=bisect_left(knots,ref)-1
                if i>=0:
                    _,e,rate=edges[i]
                    inc=min(inc,up(3*b**3*d,X*S*min(e,rate*ref//S)))
            if Xu:
                phys=p*a**4//(Xu*S**3)
                if phys<=knots[-1]:
                    z=min(z,a*l//w)
                i=bisect_left(knots,phys)-1
                if i>=0:
                    inc=min(inc,up(3*b**3*d,X*S*edges[i][1]))
            volume.append(inc)
            p=left
        if Xu and z>=GOAL:
            return step,"bridge",z
        if sum(volume)<S:
            return step,"volume",S-sum(volume)
        number=0
        for i,h in enumerate(reversed(volume),1):
            number+=h
            y[i]=min(y[i],number)
    raise ArithmeticError((a,b,lower,upper,max_steps))

def crossing(doc):
    initial=R(doc["first"])
    minimum=R(doc["mass"])
    assert R("1.1")<initial<2 and minimum>0
    for e in [R(5,4),E]:
        assert (R(1,100)+(e/80)**2)**3<=K**3*e**4
    assert K**3*100**4*R(3,200)<1 and P*39<E and P*39**2<75**2
    for p in (R(3,200),R(9,16)):
        assert 6400*(p-R(1,100))>=(100*p)**2
    assert 775*R(9,16)>64
    edges,zhigh=crossing_edges(initial)
    n=doc["mass_cells"]
    assert n==160 and doc["scale"]==str(SAVED)
    grid=[S-S*(n-i)**4*(n*n+4*i*n+10*i*i)//n**6 for i in range(n+1)]
    assert all(a<b for a,b in zip(grid,grid[1:]))
    pointer=S//20
    vol=[]
    z=[]
    diff=0
    horizons=0
    for x,y,rows in doc["cover"]:
        a,b=q.scaled(x),q.scaled(y)
        assert pointer==a<b<=31*S//100 and rows
        lower=minimum
        for l,h,nsteps,reason,value in rows:
            assert lower is not None and R(l)==lower and nsteps>0
            upper=R(h) if h else None
            assert upper is None or upper>lower
            k,result,bound=cross(edges,grid,a,b,lower,upper,nsteps)
            diff+=int((nsteps,reason)!=(k,result))
            if result=="bridge":
                assert bound>=GOAL and upper is not None
                z.append(bound)
            elif result=="volume":
                assert bound>0
                vol.append(bound)
            else:
                assert result=="horizon" and bound>=0
                horizons+=1
            lower=upper
        assert lower is None
        pointer=b
    assert pointer==31*S//100
    return dict(compactness_bins=len(doc["cover"]),volume=len(vol),crossings=len(z),
                min_volume=str(min(vol)),minimum_crossing=str(min(z)),high=str(zhigh),
                horizons=horizons,different_stops=diff)

class Repeat:
    def __init__(self,params):
        self.t=R(params["t"])
        self.end=R(params["end"])
        self.mass=R(params["mass"])
        self.lo_x,self.hi_x=scales(self.mass)
        self.k=1/R(params["cap"])
        assert self.k>=R(5,2)
        self.A=self.t*SAT
        self.C=self.end*SAT
        assert N<self.A<=self.C<=2*SAT
        self.a=band(self.A)
        self.pB=band(self.C)
        pts=sorted({self.A,self.C,*[x for x in q.nvec if self.A<x<self.C]})
        costs=[E*m/N-self.k*band(m) for m in pts]
        assert all(y>x for x,y in zip(costs,costs[1:]))
        self.low=E*self.A/N
        self.floor=self.low+self.k*(self.pB-self.a)
        assert self.floor>self.k*self.pB
        self.top=hi(log_bound((self.floor+self.pB)/(self.low+self.a))/(self.k+1))

    @lru_cache(maxsize=64)
    def reverse(self,n):
        layers=[]
        pvals=[p for _,_,p in q.data]
        for i in range(n+1):
            p=(P*(n-i)+self.a*i)/n
            j=bisect_left(pvals,p)
            x,_,l=q.data[j-1]
            y,_,u=q.data[j]
            assert l<p<=u
            m=((u-p)*x+(p-l)*y)/(u-l)
            layers.append((p,m))
        assert layers[-1]==(self.a,self.A)
        return layers

    @staticmethod
    def linear_ratio(n,a,b):
        # Store n/(a+b p) with a common integer denominator removed.
        d=lcm(n.denominator,a.denominator,b.denominator)
        return tuple((x.numerator*(d//x.denominator)) for x in (n,a,b))

    def rows(self,g,contacts):
        base=self.linear_ratio(self.low+self.a+g,self.low,R(1))
        out=[]
        for s,d in contacts:
            if d>=g:
                out.append(None)
            else:
                joint=self.linear_ratio((self.low+self.a+g)*s,self.low*s,s+g-d)
                endpoint=self.linear_ratio(self.low+self.a+d,self.low,R(1))
                out.append((s.numerator,s.denominator,*joint,*endpoint))
        return base,out

    def limit(self,p,base,contacts):
        x,y=p.as_integer_ratio()
        num,a,b=base
        den=a*y+b*x
        for item in contacts:
            if item is None:
                continue
            s,t,n1,a1,b1,n2,a2,b2=item
            if s*y<x*t:
                continue
            d1,d2=a1*y+b1*x,a2*y+b2*x
            if n1*d2<n2*d1:
                n1,d1=n2,d2
            if n1*den<num*d1:
                num,den=n1,d1
        return self.top+hi(log_bound(R(num*y,den)))

    @lru_cache(maxsize=160)
    def profile(self,g,n):
        width=(self.a-P)/n
        p0=P if g is None else min(P,g*N/(self.A-N))
        cap=None if g is None else self.floor+g
        count=up(((P-p0)/width).numerator,((P-p0)/width).denominator)
        edge=[(p0+(P-p0)*i/count,N) for i in range(count)]+self.reverse(n)
        slopes=[(self.a,R(0))]
        integral=0
        for i in reversed(range(len(edge)-1)):
            p,m=edge[i]
            t,u=edge[i+1]
            assert p<t and N<=m<=u
            integral+=hi((t-p)*(self.A-m)/m)
            slopes.append((p,R(integral,S)))
        slopes.reverse()
        if g is not None:
            base,lines=self.rows(g,slopes)
            pick=[lines[(len(lines)-1)*i//16] for i in range(17)]
        parts=[]
        def cell(p,r,e,h):
            assert p<r and e>0 and (cap is None or e<=cap)
            tau=0 if cap is None else lo((r-p)/(r+cap))
            return (lo(p),hi(r),hi(r-p),hi((r-p)/(e+p)),tau,lo((r-p)*e/(e+r)),h)
        high=(self.pB-self.a)/width
        pieces=up(high.numerator,high.denominator)
        for j in reversed(range(pieces)):
            lower=self.a+j*(self.pB-self.a)/pieces
            upper=lower+(self.pB-self.a)/pieces
            parts.append(cell(lower,upper,self.low+self.k*(lower-self.a),
                              self.top if g is not None else None))
        for i in reversed(range(len(edge)-1)):
            lower,m=edge[i]
            upper=edge[i+1][0]
            energy=E*m/N
            bound=None
            if g is not None:
                energy=max(energy,self.low*lower/(lower+g))
                bound=self.limit(lower,base,[lines[i]]+pick)
            parts.append(cell(lower,upper,energy,bound))
        accumulated=self.top
        if g is not None:
            accumulated+=hi(log_bound((self.low+self.a+g)/((E+p0)*self.A/N)))
        for j in reversed(range(n)):
            p=p0*R(j,n)**4
            r=p0*R(j+1,n)**4
            dt=up(4+4*rad(K**3*p0,4),n)
            if p>=R(1,100):
                dt=min(dt,up(1+rad(r-R(1,100),2)-rad(p-R(1,100),2),40))
            accumulated+=dt
            bound=None if g is None else max(accumulated,self.limit(p,base,pick))
            mindt=0 if cap is None else lo((r-p)/(r+cap))
            J=lo((r-p)*S/(S+1+rad(K**3*r,4)))
            parts.append((lo(p),hi(r),hi(r-p),dt,mindt,J,bound))
        assert parts[0][1]==hi(self.pB) and parts[-1][0]==0
        return parts

    def floor_fraction(self,a,b,parts,rounds):
        frac=0
        for i in range(rounds):
            xmax=S if i<3 else min(S,frac+S//200)
            xl=self.lo_x*frac**2//S**2
            xu=up(self.hi_x*xmax**2,S**2)
            L,U=a,b
            y=S
            W=up(hi(self.pB)*S**3,3*a**3)
            total=weighted=0
            minimum=S
            for p,r,w,H,h,J,budget in parts:
                assert 0<=h<=H<S//2
                wall=L-up((S-2*L)*H,S-2*H)
                assert 0<wall<=L<=U and 2*wall*y<=S**2 and 2*xl*p<=wall**2
                latent=max(y,S+xl*(W-up(r*S**3,3*wall**3))//S)
                positive=up((S*S-2*wall*latent)*S**4,
                            wall*(latent*wall**3+xl*p*S*S))
                rate=max(0,positive-S**4//(3*wall**3))
                W+=up(rate*w,S)
                Y=S+up(xu*(W-p*S**3//(3*U**3)),S)
                assert Y>=y
                un=(S*S-2*wall*y)*U**3
                ud=y*U**3+xl*p*S*S
                ln=max(0,S*S-2*U*Y)*wall**3
                ld=Y*wall**3+xu*r*S*S
                y+=xl*ln*J*S*S//(ld*U**4)
                U-=ln*h//(ld*S)
                L=max(wall,L-up(H*un,S*ud))
                if budget is not None:
                    A=up(un,ud)
                    total+=H
                    minimum=min(minimum,A)
                    weighted+=H*A
                    L=max(L,(a*S-weighted+minimum*max(0,total-budget))//S)
                assert y<=Y and L<=U
            left,right=frac,xmax
            while right-left>1:
                z=(left+right)//2
                if z*S**4+self.hi_x*W*z**3<S**5:
                    left=z
                else:
                    right=z
            frac=left
        return frac

    def pressure_grid(self,index):
        return None,self.floor+index

    def verify(self,item):
        assert R(item["pressure_left"])==self.a and R(item["pressure_right"])==self.pB
        assert R(item["energy_floor"])==self.floor
        rectangles=[]
        gaps=[]
        different=0
        for x,y,lo_value,hi_value,cfg,k,raw,ratio in item["rectangles"]:
            a,b=q.scaled(x),q.scaled(y)
            g=R(lo_value)
            h=R(hi_value) if hi_value is not None else None
            assert GOAL<=a<b<=S//2 and 0<=g and (h is None or g<h)
            self.N,n,r=cfg
            assert min(cfg)>0 and k>=0 and int(raw)>0 and 0<int(ratio)<=SAVED
            parts=self.profile(h,n)
            f=self.floor_fraction(a,b,parts,r)
            nsteps,gap=q.Model.inside(self,a,b,g,f,k+1)
            different+=int(nsteps!=k)
            assert gap>0
            gaps.append(gap)
            rectangles.append((g,h,a,b))
            if len(rectangles)%500==0:
                print("Rectangles checked",len(rectangles),file=sys.stderr,flush=True)
        # Check the compactness cover on every energy interval and its right limit.
        energies=sorted({x for l,r,_,_ in rectangles for x in [l,r] if x is not None})
        assert energies[0]==0
        for t in energies:
            edges=sorted((x,y) for l,r,x,y in rectangles if l<=t and (r is None or t<r))
            previous=GOAL
            for x,y in edges:
                assert previous==x<y
                previous=y
            assert previous==S//2
        return dict(parameters=item["parameters"],rectangles=len(rectangles),energy_bins=len(energies),
                    min_gap=str(min(gaps)),different_stops=different)

def main():
    load(Path(sys.argv[1]))
    bridge=Path(sys.argv[2])
    common=json.loads(bridge.read_bytes())
    report=dict(bridge_sha256=digest(bridge),checker_sha256=digest(Path(__file__)),
                common_sha256=digest(Path(q.__file__)),scale=str(S),bridge=crossing(common),results=[])
    print("Checked the crossing intervals.",file=sys.stderr,flush=True)
    for file in map(Path,sys.argv[3:]):
        doc=json.loads(file.read_bytes())
        assert doc["scale"]==str(SAVED) and doc["bridge_sha256"]==digest(bridge)
        assert doc["families"]
        records=[]
        for group in doc["families"]:
            start=R(group["start"])
            assert group["ranges"] and start>=R(common["first"])
            for item in group["ranges"]:
                model=Repeat(item["parameters"])
                assert model.t==start and model.mass==R(group["mass"])>=R(common["mass"])
                assert 1/model.k==R(group["cap"])
                result=model.verify(item)
                records.append(result)
                start=model.end
                print(result,file=sys.stderr,flush=True)
                model.profile.cache_clear()
                model.reverse.cache_clear()
            assert start==2
        report["results"].append(dict(sha256=digest(file),checks=records))
    print(json.dumps(report,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
