"""Check uniform bounds for outer equations of state without a fixed crust curve."""
exec(open("outer_probe.py").read().split("if __name__")[0])
from bisect import bisect_left, bisect_right
from math import isqrt
def hlower(p):
    return isqrt(p.numerator*S**2//p.denominator)
def quarter(p):
    return rt4(p.numerator*S**4//p.denominator)
def allowed(km=Q('.0058'),ec=Q('165')):
    import csv
    root=Path(os.environ['ROOT'])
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
        tests.append((label,len(vals),float(max(x[0] for x in vals))**(1/3),float(min(x[1] for x in vals))))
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
        e=max(quarter((q/km)**3),80*hlower(max(Q(0),q-Q('.01'))))
        maxh=ceil(factor,N)
        if p>=Q('.01'):
            maxh=min(maxh,ceil(hlower(q-Q('.01'))+1-hlower(p-Q('.01')),40))
        minj=dn((q-p)/(1+Q(quarter(km**3*q)+1,S)))
        u.append((dn(p),up(q),up(q-p),maxh,0,minj,None,e))
    return u

class Star:
    def __init__(self,t,end=None,m='2.0799995',cap='1/3',P='3.6',E='165',km='.0058',N=160,d=32,n=96,s=3,r=5,goal='.12',hcap=None):
        self.t=Q(t)
        self.end=self.t if end is None else Q(end)
        self.L=Q(m);self.alpha=1/Q(cap)
        self.P=Q(P);self.E=Q(E);self.km=Q(km)
        self.N=N;self.d=d;self.n=n;self.s=s;self.r=r;self.goal=dn(Q(goal))
        self.scale=factors(self.L)
        self.hcap=None if hcap is None else up(Q(hcap))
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
        self.inner=[];self.grid=[]
        for (p,e),(q,f) in zip(self.nodes,self.nodes[1:]):
            cnt=-((p-q)*4*s//1)
            for j in range(cnt):
                a=p+(q-p)*j/cnt
                b=p+(q-p)*(j+1)/cnt
                self.inner.append(v.slab(a,b,e,None))
            self.grid.append((up((q-p)/(e+p)),dn(q),dn(f)))
        edge=unknown(self.km,self.E,self.P,N)
        hs=sum(z[3] for z in self.inner)
        budget=None if self.hcap is None else hs+self.hcap
        self.slabs=[(*row[:6],budget) for row in self.inner[::-1]+edge[::-1]]
        self.hh=[0];self.ee=[0];self.pp=[0]
        for pp,pe,width,h,d,j,_,e in edge:
            self.hh.append(self.hh[-1]+h)
            self.ee.append(e)
            self.pp.append(pe-1)
        self.ee[-1]=dn(self.E)
        if self.hcap:
            self.hh=[min(k,self.hcap) for k in self.hh]
        for h,p,e in self.grid:
            self.hh.append(self.hh[-1]+h);self.pp.append(p);self.ee.append(e)
    def high(self,a,b,it=64):
        vv=v.mass_fraction(a,b,self.slabs,self.scale,self.r)
        if vv is None:return None,0,0
        num,delta=v.core(a,b,vv,self.scale,self.ph,self.eh,self.alpha,self.n,it)
        return num,delta,vv
    def radial(self,a,b,N=192,it=20):
        X=self.scale[0]*S*S//(b*b)
        D=[a]*(N+1)
        V=[0]*(N+1)
        for k in range(1,it+1):
            h=0;z=S
            mass=[0]*(N+1)
            for i in range(N,0,-1):
                j=i-1
                if h<=self.hh[-1]:
                    z=min(z,D[i]*j*j//(N*N))
                idx=max(0,bisect_left(self.hh,h)-1)
                mass[i]=self.ee[idx]*(i**3-j**3)
                den=S*N*N-2*j*j*D[i]
                if den<=0:return k,'horizon',-den
                h+=S*(D[i]+V[i])*(2*i-1)//(2*den)
                V[i]=max(V[i],X*self.pp[idx]//S)
            if z>=self.goal:return k,'bridge',z
            total=sum(mass)
            diff=X*total//(3*S*N**3)-b
            if diff>0:return k,'mass',diff
            partial=0
            for i in range(1,N+1):
                partial+=mass[i]
                D[i]=max(D[i],X*partial//(3*S*i**3))
        return None,diff/S,z/S

def test(t,m='2.0799995',**kwargs):
    c=Star(t,m=m,**kwargs)
    print('test',t,m,kwargs,'H',c.hh[-1]/S,'power',sum(z[3] for z in c.slabs)/S,flush=True)
    for i in range(10,32):
        a=i*S//100;b=a+S//1000
        lo=c.radial(a,b,N=128,it=12)
        hi=c.high(a,a+S//10000,it=30)
        print(i,lo[:2] if lo[0] else lo,hi[0],round(hi[1]/S,5),flush=True)
if __name__=='__main__':
    print(allowed(),flush=True)
    test('1.7')
    test('1.8')
    test('2',m='1.9999995')
