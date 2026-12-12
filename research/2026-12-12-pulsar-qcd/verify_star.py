"""Reconstruct the physical comparison from the source tables and the closed covers."""
import json, hashlib, subprocess, ctypes as c
from fractions import Fraction as F
from functools import cache
from pathlib import Path
from math import floor, ceil, isqrt
from bisect import bisect_left,bisect_right
assert __debug__
R=Path(__file__).resolve().parents[2]
files=[R/'starcream/qcd/hebeler.csv']+[R/'experiments/attack_qcd_phase_boundary/inputs'/k for k in ['eft_low.dat','eft_high.dat']]
digests={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
def read(f):
    return [(F(x)*25/4,F(p)) for x,p,*_ in (l.split() for l in f.read_text().splitlines())]
down,up=map(read,files[1:])
N=F('1.1')
def interp(data,z):
    i=bisect_left(data,(z,))
    l,a=data[i-1]; r,b=data[i]
    assert l<=z<=r
    return ((z-l)*b+(r-z)*a)/(r-l)
assert all(0<q-p<28*(b-a) for (a,p),(b,q) in zip(up,up[1:]) if b>=N)
assert all(p<q for (a,p),(b,q) in zip(down,down[1:]) if b>=N)
B=2**45
def low(x):return floor(x*B)
def high(x):return ceil(x*B)
def entry(p,q,h,d,j,H=None):
    return (low(p/1000),high(q/1000),high(h),low(d),low(j/1000),-1 if H is None else high(H))
@cache
def outside(var,k):
    result=[]
    if var:
        cap=interp(up,N); count=32*k; K=F('.0058')
        r=F(isqrt(isqrt(floor(B**4*K**3*cap)))+1,B)
        p=F(0)
        for i in range(1,count+1):
            q=cap*F(i,count)**4
            h=4*r/count
            if p>F('.01'):
                e=F(80*isqrt(floor((p-F('.01'))*B**2)),B)
                h=min(h,(q-p)/(p+e))
            result.append(entry(p,q,h,0,(q-p)/(1+r*i/count)))
            p=q
    else:
        table=[(F(p),F(e)) for a,p,e,*_ in (z.split(',') for z in files[0].read_text().splitlines()[1:]) if F(a)!=F(1,160)]
        (u,v),(w,x)=table[:2]
        table.insert(0,(F(),(w*v-u*x)/(w-u)))
        for (p,e),(q,f) in zip(table,table[1:]):
            assert 0<e<f and 0<=p<q
            m=(q-p)/(f-e);d=p-m*e
            for y in [e,f,min(f,max(e,3200*m)),min(f,max(e,-4*d/m))]:
                assert (m*y+d)**3<=F('.0058')**3*y**4 and m*y+d<=F('.01')+(y/80)**2
            for i in range(k):
                z=(q-p)/k;de=(f-e)/k
                l=p+z*i;r=l+z;y=e+de*i
                result.append(entry(l,r,z/(y+l),z/(y+de+r),z*y/(y+r)))
    return result
@cache
def make(a,b,alpha,var,k,hi,upper_only):
    start=interp(up,N) if var else F('2.163')
    pmin=interp(down,N) if var else start
    val=(165 if var else F('167.8'))/N
    knots=[N]+[x for x,_ in down if N<x<a]+[a]
    lines=[];edges=[]
    # A separate lower sum, with a midpoint on each panel.
    for i,x in enumerate(knots):
        edges.append(interp(up,x))
        p=max(pmin,interp(down,x))
        lines.append((p,val+p/x))
        if x!=a:
            y=knots[i+1];t=(x+y)/2
            val+=F(low(p*(1/x-1/t)+max(pmin,interp(down,t))*(1/t-1/y)),B)
    if upper_only:
        assert not var and hi is None
        val=F('167.8')/N+start*(1/N-1/a)
        lines=[(start,F('169.963')/N)]
    lines=lines[::max(1,len(lines)//40)]+[lines[-1]]
    ea=val*a;pa=edges[-1];pb=interp(up,b)
    eb=ea+alpha*(pb-pa)
    H=(pb-pa)/(pa+ea)
    t=outside(var,k).copy()
    for l,r in [(start,pa),(pa,pb)]:
        count=ceil(3*k*(r-l))
        for i in range(count):
            z=(r-l)/count;p=l+z*i;q=p+z
            lim=None
            if l==pa:
                E=ea+alpha*(p-pa)
                if hi is not None:lim=H
            else:
                n=knots[bisect_right(edges,p)-1]
                if hi is not None:
                    den=F(0)
                    for d,mu in lines:
                        if d<=p:
                            den=max(den,mu*a+p-d)
                            if d<p:n=max(n,(p-d)*a/(ea+hi+p-a*mu))
                    r0=(ea+hi+pa-den)/(ea+hi+pa+den)
                    assert 0<=r0<1
                    lim=H+2*(r0+r0**3/3+r0**5/(5*(1-r0**2)))
                E=max(n*v-u for u,v in lines)
            t.append(entry(p,q,z/(E+p),0 if hi is None else z/(eb+hi+q),z*E/(E+q),lim))
    return eb,pb,(I*(6*len(t)))(*(v for row in reversed(t) for v in row))
I=c.c_longlong
def reference(m):
    def series(n,b):return sum(F((-1)**j,b**(2*j+1)*(2*j+1)) for j in range(n))
    pi=16*series(18,5)-4*series(7,239)
    return low(4000*pi*F('6.67430e-11')*F('1.602176634e38')*(m*F('1.3271244e17'))**2/299792458**8)
def run():
    subprocess.run(['clang++','-std=c++17','-O3','-ftrapv','-dynamiclib','replay.cpp','-o','.tmp/other.dylib'],check=True)
    verify=c.CDLL(str(Path('.tmp/other.dylib').absolute())).check
    verify.argtypes=[I]*6+[c.POINTER(I),c.c_int,I,c.POINTER(I)]
    report={}
    for name in ['phase','speed','refine','upper']:
        path=Path('artifacts/'+name+'.json')
        cert=json.loads(path.read_text());assert cert['hashes']==digests
        s=cert['scale']; result=[]; parts={}
        for r in cert['rows']:
            par=r['parameters'];a,b,m,q=[F(par[key]) for key in ('a','b','m','q')]
            var=par.get('var',False);g=F(par.get('g0','0'));h=par.get('g1')
            assert nmin<=a<=b<=2 and 1/q<=4 and m>=F('1.949')
            assert any(F(l)<=a and b<=F(u) for l,u in [('1.4','1.6'),('1.6','1.75'),('1.75','1.90'),('1.90','2')])
            if name in ['phase','refine']:
                assert m==F('2.0799995') and q==F(1,3)
                key=(var,a,b)
                assert g==parts.get(key,0)
                parts[key]=F(h) if h else None
            else:
                assert not var and not g and h is None
                assert a==parts.get(m,nmin)
                parts[m]=b
            E,P,t=make(a,b,1/q,var,par['sub']+1,F(h) if h else None,name=='upper')
            args=[reference(m),low((E+g)/1000),low(P/1000),low(1/q),t,len(t)//6,par['n']+17]
            pos=s//8;ks=[]
            for l,u,old,v,d in r['cover']:
                assert l==pos and u>l and d>0 and old!=0
                pos=u
                out=I()
                res=verify(l*B//s,-(-u*B//s),*args,c.byref(out))
                assert res,(par,l,u)
                ks.append(res)
            assert 2*pos==s
            result.append([len(ks),min(ks),max(ks)])
            if len(result)%10==0:print(name,len(result),flush=True)
        if name in ['phase','refine']:
            for v,x,end in ([(False,'1.590','2'),(True,'1.640','2')] if name=='phase' else [(False,'1.588','1.590'),(True,'1.638','1.640')]):
                edge=F(x)
                for flag,a,b in sorted(parts):
                    if flag==v:
                        assert edge==a and parts[flag,a,b] is None
                        edge=b
                assert edge==F(end)
        else:
            assert set(parts)=={F(m,100)-F('.0000005') for m in (195,200,204,205,206,207,208)}
            assert all(edge==2 for edge in parts.values())
        report[name]=dict(file_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),checked=sum(z[0] for z in result),cases=result)
        print(name,report[name]['checked'],flush=True)
    Path('artifacts/independent.json').write_text(json.dumps(dict(scale=B,**report),separators=(',',':'))+'\n')
nmin=F('1.4')
if __name__=='__main__':run()
