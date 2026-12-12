"""Directed elementary functions and the four released cosmology inputs."""
import hashlib
import math
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import numpy as np

if not __debug__:raise RuntimeError('Run with assertions enabled.')
HASH={'mean.txt':'9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585',
      'cov.txt':'252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509',
      'pantheon_plus.dat':'1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8',
      'pantheon_plus_cov.txt':'abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc'}
P=10**38
OBS=10**30
CD=2*10**8
DEN=10**11
GRID=10**12

def ceil(a,b):
    return -((-a)//b)

def scale(v,x):
    a,b=v
    return (a*x,b*x) if x>=0 else (b*x,a*x)

def add(a,b):
    return a[0]+b[0],a[1]+b[1]

def squaremax(v):
    return max(v[0]**2,v[1]**2)

def reduced_ln(v):
    assert 1<=v<=2
    t=(v-1)/(v+1)
    a=p=math.floor(P*t);b=q=math.ceil(P*t)
    lo=hi=0
    for k in range(1,92,2):
        lo+=2*p//k;hi+=ceil(2*q,k)
        p=p*a*a//(P*P);q=ceil(q*b*b,P*P)
    return F(lo,P),F(hi+ceil(18*q,8*93),P)

LOG2=reduced_ln(F(2))
@lru_cache(maxsize=50000)
def ln(x):
    assert x>0
    k=x.numerator.bit_length()-x.denominator.bit_length()
    v=F(x)/F(2)**k
    if v<1:k-=1;v*=2
    return add(reduced_ln(v),scale(LOG2,k))

K=(5/ln(10)[1],5/ln(10)[0])

def mag(x):
    products=[a*b for a in ln(x) for b in K]
    return min(products),max(products)

def root(x):
    a=math.isqrt(x.numerator*P*P//x.denominator)
    return F(a,P),F(a+1,P)

def exp_neg(v):
    assert 0<=v<=30
    s=0
    while v>F(1,2):v/=2;s+=1
    term=total=F(1)
    for j in range(1,36):
        term*=-v/j
        total+=term
    lo=math.floor(P*total);hi=math.ceil(P*(total-term*v/36))
    for _ in range(s):
        lo=lo*lo//P;hi=ceil(hi*hi,P)
    assert lo>0
    return F(lo,P),F(hi,P)

def forward(t,M,rd):
    v=F(t-M,GRID)-25
    return F(GRID,rd)/exp_neg(v/K[1])[1],F(GRID,rd)/exp_neg(v/K[0])[0]

def scalar(y,v,u):
    assert u
    disc=add((y*y,y*y),scale(K,-4*u*v))
    assert disc[0]>0
    a=(y+root(disc[0])[0])/2
    b=(y+root(disc[1])[1])/2
    sq=0 if a<=y<=b else min((a-y)**2,(b-y)**2)
    return sq/v+scale((25+mag(145*a)[0],25+mag(145*b)[1]),2*u)[0]

def integer(s):
    a,sep,b=s.strip().partition('.')
    assert sep=='.' and 0<len(b)<=8 and b.isdigit() and abs(int(a))<5
    return (-1 if a.startswith('-') else 1)*(abs(int(a))*10**8+int(b.ljust(8,'0')))

def micro(v):
    t=F(v)*10**6
    assert t.denominator==1
    return int(t)

def certify_eigen(C):
    # The float calculation proposes an integer Gram factor only.
    n=len(C);S=10**8
    L=np.rint(np.linalg.cholesky(C/CD-np.eye(n)/2000)*S).astype(np.int64)
    assert np.all((-S<L)&(L<S))
    bound=n*int(np.abs(L).max())**2
    assert bound+int(np.abs(C).max())*(S//2)+S*S//2000<2**63
    residual=C*(S//2)-np.einsum('ik,jk->ij',L,L,optimize=False)
    residual.flat[::n+1]-=S*S//2000
    assert n*int(np.abs(residual).max())<2**63
    eta=F(1,2000)-F(int(np.abs(residual).sum(1).max()),S*S)
    assert eta>0
    return eta

class Data:
    def __init__(self,root):
        folder=Path(root)/'datasets'/'cosmology'
        for name,expected in HASH.items():
            with (folder/name).open('rb') as stream:
                assert hashlib.file_digest(stream,'sha256').hexdigest()==expected
        def rows(name):
            return [r.split() for r in (folder/name).read_text().splitlines() if r and not r.startswith('#')]
        self.bao=b=rows('mean.txt')
        self.cov=cc=[[F(x) for x in row] for row in rows('cov.txt')]
        assert len(b)==len(cc)==13 and all(len(row)==13 for row in cc)
        assert all(cc[i][j]==cc[j][i] for i in range(13) for j in range(13))
        schur=[r.copy() for r in cc]
        for i in range(13):
            assert schur[i][i]>0
            for j in range(i+1,13):
                for k in range(i+1,13):
                    schur[j][k]-=schur[j][i]*schur[i][k]/schur[i][i]
        self.dm=dm=[i for i,(_,_,name) in enumerate(b) if name=='DM_over_rs']
        dh=[i for i,(_,_,name) in enumerate(b) if name=='DH_over_rs']
        assert len(dm)==len(dh)==6 and b[0][2]=='DV_over_rs'
        assert len(set(b[i][0] for i in dh+[0]))==7
        assert all(not cc[i][j] for i in dm for j in dm if i!=j)
        self.centers=[micro(b[i][0]) for i in dm]
        self.y=[F(b[i][1]) for i in dm];self.v=[cc[i][i] for i in dm]
        raw=rows('pantheon_plus.dat')
        fields=raw.pop(0);mask=[];obs=[];nodes=[]
        for row in raw:
            a=dict(zip(fields,row))
            cal=int(a['IS_CALIBRATOR'])
            z=micro(a['zHD'])
            mask.append(bool(cal or z>10000))
            if not mask[-1]:continue
            mb=F(a['m_b_corr'])
            if cal:
                dist=F(a['CEPH_DIST'])
                obs.append((mb-dist,mb-dist));nodes.append(None)
            else:
                obs.append(add((mb,mb),scale(mag(1+F(a['zHEL'])),-1)));nodes.append(z)
        self.obs=[(math.floor(a*OBS),math.ceil(b*OBS)) for a,b in obs]
        self.z=sorted(set(nodes)-{None});self.N=len(self.z)
        ix={z:i for i,z in enumerate(self.z+[None])}
        self.ids=[ix[z] for z in nodes]
        self.n=len(nodes)
        assert self.n==1657 and self.N==1399 and nodes.count(None)==77
        with (folder/'pantheon_plus_cov.txt').open() as f:
            n=int(f.readline());assert n==len(mask)
            ci=np.fromiter((integer(x) for x in f),dtype=np.int64,count=n*n).reshape(n,n)
            assert not f.read().strip()
        ci=ci[np.ix_(mask,mask)]
        self.C=ci+ci.T
        assert self.n*int(abs(self.C).max())*10**7<2**63
        self.eta=certify_eigen(self.C)
        self.col=[None]*self.N
        for row,i in enumerate(self.ids):
            if i==self.N:continue
            k=self.col[i]
            if k is None or self.C[k,k]>self.C[row,row]:self.col[i]=row
        assert None not in self.col

    def dot(self,ws):
        assert type(ws)==list and len(ws)==self.n and all(type(w)==int and abs(w)<10**15 for w in ws)
        t=np.array(ws,dtype=np.int64)
        sums=np.zeros(self.n,dtype=object)
        r=10**7;unit=1
        while t.any():
            u=np.sign(t)*(np.abs(t)%r)
            sums+=(self.C@u).astype(object)*unit
            t=(t-u)//r;unit*=r
        return sums.tolist()
