"""Second directed calculation of the uncertain stellar-envelope comparisons."""
from bisect import bisect_left, bisect_right
from csv import DictReader
from fractions import Fraction as R
from functools import cache
from hashlib import sha256
from math import comb
from pathlib import Path
import json
import sys

if not __debug__:
    raise SystemExit("Enable assertions.")
B = 10**34
DATA = 10**24
N0 = R(22,125)
NS = R(4,25)
P0 = R(2163,1000)
E0 = R(839,5)
MU = (E0+P0)/N0
def low(v):return v*B//1
def high(v):return -low(-v)
def over(a,d):
    assert d>0
    return -((-a)//d)
def scaled(x):return int(x)*(B//DATA)
def sha(f):return sha256(f.read_bytes()).hexdigest()
def level(n):return MU*n-P0

def load_inputs(root):
    global crust, data, nvec
    table=root/'starcream/qcd/hebeler.csv'
    assert sha(table)=='a4ea73e7cecb8855ee8f90dea043de28b1c3dcf26977d4a2bc81d95f3927f693'
    with table.open() as f:
        crust=[(R(x['p_soft']),R(x['e_soft'])) for x in DictReader(f)
               if R(x['n_over_nsat'])!=R(1,160)]
    (p,e),(q,f)=crust[:2]
    crust.insert(0,(R(0),(e*q-f*p)/(q-p)))
    assert crust[-1] == (P0,E0) and crust[0][1]>0
    for (p,e),(q,f) in zip(crust,crust[1:]):
        assert f>e>=30*p and q>p and f>=30*q
    folder=root/'experiments/attack_qcd_phase_boundary/inputs'
    h=folder/'eft_high.dat'
    l=folder/'eft_low.dat'
    assert sha(h)=='d1ff4a28f85969faa2f9d69a6359eff4303220b49b93def750278080c9380a49'
    assert sha(l)=='99a394e2a3bb45ed534063436b18926459d342679394918546e9708d182add01'
    data=[]
    for ls,hs in zip(l.read_text().splitlines(),h.read_text().splitlines(),strict=True):
        n,lo,_=map(R,ls.split())
        m,hi,_=map(R,hs.split())
        assert n==m
        if n>=R(7,40):
            assert lo<hi
            data.append((n,lo,hi))
    for row,nxt in zip(data,data[1:]):
        assert all(i<j for i,j in zip(row,nxt))
    nvec=[x for x,_,_ in data]
    assert nvec[0]<N0< nvec[-1]==2*NS
    assert value(N0,1)<P0<value(N0,2)

def value(n,j):
    i=bisect_left(nvec,n)
    a,b=data[i-1],data[i]
    assert a[0]<=n<=b[0]
    return ((n-a[0])*b[j]+(b[0]-n)*a[j])/(b[0]-a[0])

def powers(L):
    def atan(z):
        total=R(0)
        for k in range(34):
            total+=R((-1)**k,z**(1+2*k)*(1+2*k))
        return total,total+R(1,z**69*69)
    a,b=atan(5)
    c,d=atan(239)
    C=299792458
    r=L*132712440000000000/(C*C)
    factor=r*r*R(667430,10**16)*160217663400000000000000000000000000000/C**4
    return low((64*a-16*d)*factor),high((64*b-16*c)*factor)

@cache
def crust_grid(n):
    result=[]
    for (p,e),(q,f) in zip(crust,crust[1:]):
        for i in range(n):
            result.append((p+(q-p)*i/n,p+(q-p)*(i+1)/n,
                           e+(f-e)*i/n,e+(f-e)*(i+1)/n))
    return result

@cache
def low_grid():
    left=[0]
    right=[0]
    energies=[low(crust[0][1])]
    pressures=[0]
    for p,q,e,f in crust_grid(128):
        left.append(left[-1]+low((q-p)/(f+q)))
        right.append(right[-1]+high((q-p)/(e+p)))
        energies.append(low(f))
        pressures.append(low(q))
    return left,right,energies,pressures

class Model:
    def __init__(self,item):
        self.p=item['parameters']
        x=self.p
        self.mass=R(x['mass'])
        self.k=1/R(x['cap'])
        self.n=R(x['t'])*NS
        self.u=R(x.get('end',x['t']))*NS
        self.lo_x,self.hi_x=powers(self.mass)
        self.goal=low(R(x['start']))
        self.N=x['radial']
        self.nr=item['total_radial_cells']
        self.groups=[R(0)]+[R(t) for t in x['gaps']]+[None]
        assert all(i<j for i,j in zip(self.groups,self.groups[1:-1]))
        self.solo='pressure' in x
        self.edges=[(N0,P0)]+[(n,value(n,2)) for i in range(1,x['points']+1)
                                for n in [N0+i*(self.n-N0)/x['points']]]
        if self.solo:
            assert x['points']==1 and not x['below']
            self.edges[-1]=(self.n,R(x['pressure']))
        self.pA=self.edges[-1][1]
        self.pB=self.pA
        if self.u>self.n:
            self.pB=value(self.u,2)
            nodes=[self.n]+[n for n in nvec if self.n<n<self.u]+[self.u]
            support=[level(n)-self.k*value(n,2) for n in nodes]
            assert all(t<v for t,v in zip(support,support[1:]))
        self.deltaP=self.pB-self.pA
        self.lines=[(P0,MU)]
        self.cut=level(self.n)
        if x['below']:
            vals=[N0]+[n for n in nvec if N0<n<self.n]+[self.n]
            floor=low(E0/N0)
            for na,nb in zip(vals,vals[1:]):
                floor+=low(max(P0,value(na,1))*(nb-na)/(na*nb))
                pressure=max(P0,value(nb,1))
                self.lines.append((pressure,R(floor,B)+pressure/nb))
            self.cut=max(self.cut,R(floor,B)*self.n)
        self.edge=self.cut+self.k*self.deltaP
        assert self.edge>=R(item['energy_floor'])
        if 'upper_pressure' in item:
            assert self.pB==R(item['upper_pressure'])
        self.build_inverse()
        self.cache={}

    def build_inverse(self):
        left,right,en,pr=low_grid()
        self.left=left
        self.hh=list(right)
        self.ener=list(en)
        self.pr=list(pr)
        for (n,p),(m,q) in zip(self.edges,self.edges[1:]):
            self.hh.append(self.hh[-1]+high((q-p)/(level(n)+p)))
            self.pr.append(low(q))
            self.ener.append(low(level(m)))
        if self.deltaP:
            self.hh.append(self.hh[-1]+high(self.deltaP/(level(self.n)+self.pA)))
            self.ener.append(low(level(self.n)+self.k*self.deltaP))
            self.pr.append(low(self.pB))

    def pressure_grid(self,index):
        if index in self.cache:return self.cache[index]
        g0,g1=(0,None) if index<0 else self.groups[index:index+2]
        ceilE=None if g1 is None else self.edge+g1
        layerlist=[]
        sub=self.p['sub']
        for (n,p),(m,q) in zip(self.edges,self.edges[1:]):
            count=high((q-p)*4*sub)
            count=over(count,B)
            for i in range(count):
                a=p+(q-p)*i/count
                b=p+(q-p)*(i+1)/count
                s=a if self.solo else p
                Emin=level(n)
                budget=None
                if g1 is not None:
                    # Use an exact upper estimate of log(E_high/E_low) by the first two
                    # terms of the odd series and a geometric bound on all later terms.
                    ep=self.cut+g1+self.pA
                    j=max(k for k,(pj,_) in enumerate(self.lines) if pj<=s)
                    pj,mu=self.lines[j]
                    den=self.n*mu+s-pj
                    assert ep>=den>0
                    t=(ep-den)/(ep+den)
                    budget=high(2*(t+t**3/3+t**5/(5*(1-t*t))))
                    budget+=high(self.deltaP/(self.cut+self.pA))
                    n_bound=n
                    for k in {0,j,j//2,3*j//4,7*j//8}:
                        pk,muk=self.lines[k]
                        if s>pk:
                            v=self.n*(s-pk)/(self.cut+g1+s-self.n*muk)
                            n_bound=max(n_bound,v)
                    assert n_bound<=self.n
                    Emin=max(muk*n_bound-pk for pk,muk in self.lines[::16]+self.lines[-1:])
                layerlist.append((a,b,Emin,ceilE,budget))
        if self.deltaP:
            count=over(high(self.deltaP*4*sub),B)
            for i in range(count):
                a=self.pA+i*self.deltaP/count
                b=a+self.deltaP/count
                h=None if g1 is None else high(self.deltaP/(self.cut+self.pA))
                layerlist.append((a,b,self.cut,ceilE,h))
        layers=[]
        for a,b,e,f,h in layerlist[::-1]+[(p,q,w,v,None) for p,q,w,v in crust_grid(sub)[::-1]]:
            assert b>a>=0 and e>0 and (f is None or f>=e)
            layers.append((low(a),high(b),high(b-a),high((b-a)/(a+e)),
                           0 if f is None else low((b-a)/(b+f)),low((b-a)*e/(e+b)),h))
        self.cache[index]=(layers,self.edge+g0)
        return self.cache[index]

    def surface(self,left,right,stored):
        n=self.nr
        a,b=left,right
        x=self.lo_x*B*B//(b*b)
        cumulative=[None]*(n+1)
        cumulative[n]=0
        h0=0
        for i in reversed(range(1,n)):
            if B*i<=2*n*b:break
            term=over(11*b*B*n,10*i*(B*i-2*n*b))
            h0+=term
            j=bisect_right(self.left,h0)
            if j == len(self.left):break
            cumulative[i]=cumulative[i+1]+(self.ener[j]+1)*(3*i*(i+1)+1)
        d=[a]*(n+1)
        v=[0]*(n+1)
        for it in range(1,stored+1):
            h=0
            bound=B//2
            integral=[0]*(n+1)
            for i in reversed(range(1,n+1)):
                j=i-1
                if h<=self.hh[-1]:
                    bound=min(bound,d[i]*j*j//(n*n))
                index=max(0,bisect_left(self.hh,h)-1)
                f=self.ener[index]
                integral[i]=f*(1+3*i*j)
                denom=2*(B*n*n-2*j*j*d[i])
                assert denom>0
                h+=B*(d[i]+v[i])*(2*j+1)//denom
                v[i]=max(v[i],self.pr[index]*x//B)
            if bound>=self.goal:
                return it,"bridge",bound
            moment=sum(integral)
            diff=x*moment//(3*n**3*B)-b
            if diff>0:return it,"mass",diff
            partial=0
            for i in range(1,n+1):
                partial+=integral[i]
                lower=x*partial//(3*i**3*B)
                if cumulative[i] is not None:
                    lower=max(lower,(a*moment-b*cumulative[i])*n**3//(moment*i**3))
                d[i]=max(d[i],lower)
        raise ArithmeticError(("total", a,b,stored,diff,bound))

    def outer(self,a,b,idx):
        layers,_=self.pressure_grid(idx)
        upper_x=self.hi_x
        v=0
        for iteration in range(self.p['count']):
            lower_x=self.lo_x*v*v//(B*B)
            lower,upper=a,b
            mass=B
            barrier=over(high(self.pB)*B**3,3*a**3)
            # Independently accumulate the weighted unspent enthalpy.
            weight=B
            spent=cost=0
            for pl,pu,width,tmax,tmin,jmin,budget in layers:
                wall=lower-over((B-2*lower)*tmax,B-2*tmax)
                assert 0<wall<=lower<=upper and 2*wall*mass<=B**2
                ybound=max(mass,B+lower_x*(barrier-over(pu*B**3,3*wall**3))//B)
                assert 2*lower_x*pl<=wall*wall
                rhs=over((B*B-2*wall*ybound)*B**4,
                         wall*(ybound*wall**3+lower_x*pl*B*B))
                slope=max(0,rhs-B**4//(3*wall**3))
                barrier+=over(slope*width,B)
                ym=B+over(upper_x*(barrier-pl*B**3//(3*upper**3)),B)
                assert ym>=mass
                uu=(B*B-2*wall*mass)*upper**3
                ud=mass*upper**3+lower_x*pl*B*B
                lu=max(0,B*B-2*upper*ym)*wall**3
                ld=ym*wall**3+upper_x*pu*B*B
                da=over(uu,ud)
                dm=(lower_x*lu*jmin*B*B)//(ld*upper**4)
                # lu/ld is B times the rate. The mass increment uses the same ratio.
                lower=max(wall,lower-over(uu*tmax,B*ud))
                upper-=lu*tmin//(B*ld)
                mass+=dm
                if budget is not None:
                    weight=min(weight,da)
                    spent+=tmax
                    cost+=tmax*da
                    tightened=(a*B-cost+weight*max(0,spent-budget))//B
                    lower=max(lower,tightened)
                assert mass<=ym and lower<=upper
            xl=v
            xr=B
            while xr-xl>1:
                mid=(xl+xr)//2
                if mid*B**4+mid**3*barrier*upper_x<B**5:xl=mid
                else:xr=mid
            v=xl
        return v

    def inside(self,a,b,index,v,limit):
        _,E=self.pressure_grid(index)
        N=self.N
        k,r=self.k.as_integer_ratio()
        factor=self.lo_x*v*v//(b*b)
        P=int(factor*self.pB)
        C=int(factor*(E-self.k*self.pB))
        assert C>0
        constant=(k*P+r*C)//(3*r)
        if constant>b:return 0,constant-b
        dens=[a]*(N+1)
        retained=[0]*(N+1)
        grid=quadrature(N)
        for it in range(1,limit+1):
            Q=P
            running=0
            fourth=[0]*(N+1)
            first=[0]*(N+1)
            for i in reversed(range(1,N+1)):
                j=i-1
                dl=dens[i]
                den=B*N*N-2*dl*j*j
                assert den>0
                ent=C*r+(k+r)*Q
                base=((dl+Q)*ent*N*N)//(r*den)
                dv=base*j//(N*N)
                dd=(k*N**3*retained[j])//(r*i**4)
                inward=base+(2*j*j*dd*base)//den
                inward+=((dl+Q)*(r+k)*dv*N*N)//(r*den)
                inward+=(ent*(dv+dd)*N*N)//(r*den)
                outward=base+(4*dl*j*base)//den
                (l1,r1,d1),(l4,r4,d4)=grid[i]
                fourth[i]=(l4*inward+r4*outward)//d4
                first[i]=(l1*inward+r1*outward)//d1
                Q+=first[i]
                running+=fourth[i]
                diff=constant+k*running//(3*r)-b
                if diff>0:return it,diff
            after=sum(first)
            before=0
            for i in range(1,N+1):
                before+=fourth[i]
                after-=first[i]
                retained[i]=max(retained[i],before)
                # The fourth moment upper sum includes one unit per rounded cell.
                gain=k*(before*N**3+(after-running-N)*i**3)//(3*r*i**3)
                dens[i]=max(dens[i],a+gain)
        raise ArithmeticError(("core", a,b,index,v,limit))

@cache
def quadrature(N):
    def local(i,d):
        # Integrate the binomial expansion in the local coordinate on [0,1].
        vals=[comb(d,j)*(i-1)**(d-j) for j in range(d+1)]
        L=sum(R(t,(j+1)*(j+2)) for j,t in enumerate(vals))
        H=sum(R(t,j+2) for j,t in enumerate(vals))
        m=(d+1)*(d+2)
        assert (m*L).denominator==(m*H).denominator==1
        return int(m*L),int(m*H),m*N**(d+1)
    return [None]+[(local(i,1),local(i,4)) for i in range(1,N+1)]

def verification(entry):
    m=Model(entry)
    cursor=0
    small=[]
    bridges=[]
    changes=0
    for x,y,k,kind,value in entry['total']:
        left,right=scaled(x),scaled(y)
        assert cursor==left<right<=B//2
        n,rule,z=m.surface(left,right,k)
        if (n,rule)!=(k,kind):changes+=1
        assert z>0
        (small if rule=="mass" else bridges).append(z)
        cursor=right
    assert cursor==B//2
    covering=[[] for _ in range(len(m.groups)-1)]
    core=[]
    for x,y,i,k,old,ratio in entry['core']:
        a,b=scaled(x),scaled(y)
        assert m.goal<=a<b<=B//2 and -1<=i<len(covering)
        v=m.outer(a,b,i)
        n,z=m.inside(a,b,i,v,k)
        if n!=k: changes+=1
        assert z>0
        core.append(z)
        for group,rows in enumerate(covering):
            if i==-1 or i==group:rows.append((a,b))
    for rows in covering:
        cursor=m.goal
        for l,h in sorted(rows):
            assert cursor==l
            cursor=h
        assert cursor==B//2
    return dict(density=str(m.n/NS),density_end=str(m.u/NS),mass=str(m.mass),cap=str(1/m.k),
                pressure=str(m.pB),mass_intervals=len(small),bridges=len(bridges),
                core_intervals=len(core),earlier_or_different=changes,
                total_excess=str(min(small)),bridge_floor=str(min(bridges)),core_excess=str(min(core)))

def replay():
    load_inputs(Path(sys.argv[1]))
    result=[]
    for file in map(Path,sys.argv[2:]):
        item=json.loads(file.read_bytes())
        selected=[]
        assert item["scale"]==str(DATA)
        if "families" not in item:
            selected=item["cases"]
        else:
            for group in item['families']:
                current=R(group['start'])
                for part in group['ranges']:
                    p=part['parameters']
                    assert R(p['t'])==current<R(p['end'])
                    current=R(p['end'])
                    assert R(p['cap'])==R(group['cap']) and R(p['mass'])==R(group['mass'])
                    selected.append(part)
                assert current==2
        assert selected
        out=[]
        for part in selected:
            r=verification(part)
            out.append(r)
            print(file.name,r,flush=True,file=sys.stderr)
        result.append(dict(record=file.name,sha256=sha(file),results=out))
    print(json.dumps(dict(scale=str(B),method="Separate implementation with 34 decimal places and local binomial moments.",
                          checker_sha256=sha(Path(__file__)),records=result),indent=1))
if __name__=="__main__":
    replay()
