"""Rebuild the distance-ladder certificates with the Python standard library."""
import argparse
import hashlib
import json
import math
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

HERE=Path(__file__).resolve().parent
DATA=HERE.parents[1]/'datasets'/'cosmology'
HASH={'mean.txt':'9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585',
      'cov.txt':'252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509',
      'pantheon_plus.dat':'1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8',
      'pantheon_plus_cov.txt':'abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc'}
UNIT=10**6
GRID=10**38
ORDER=('sn','free','fixed')
SLOPES=('K0p5','K1p0','K2p0','K5p0','K10p0','K25p0','K100p0')
BRANCHES=ORDER+('K0p5','K2p0')


def check(condition, text):
    if not condition: raise ValueError(text)


def digest(path):
    with path.open('rb') as stream: return hashlib.file_digest(stream,'sha256').hexdigest()


def ceil_div(a,b): return -((-a)//b)


def log_reduced(x):
    """Bound 2 atanh((x-1)/(x+1)) for 1 <= x <= 2 by directed integers."""
    check(1<=x<=2,'Logarithm reduction failed.')
    t=(x-1)/(x+1)
    p=t.numerator*GRID//t.denominator
    q=ceil_div(t.numerator*GRID,t.denominator)
    lo,hi=p,q
    total_lo=total_hi=0
    for k in range(46):
        total_lo+=2*lo//(2*k+1)
        total_hi+=ceil_div(2*hi,2*k+1)
        lo=lo*p*p//GRID**2
        hi=ceil_div(hi*q*q,GRID**2)
    # t <= 1/3. The omitted geometric tail is at most 2*(9/8)*t^93/93.
    return F(total_lo,GRID),F(total_hi+ceil_div(18*hi,8*93),GRID)


def add(a,b):return (a[0]+b[0],a[1]+b[1])


def scale(a,s):return (a[0]*s,a[1]*s) if s>=0 else (a[1]*s,a[0]*s)


def mul(a,b):
    t=[v*w for v in a for w in b]
    return min(t),max(t)


def square(a):
    return (0 if a[0]<=0<=a[1] else min(v*v for v in a), max(v*v for v in a))


@lru_cache(maxsize=4096)
def ln(x):
    check(x>0,'Logarithm requires a positive argument.')
    k=x.numerator.bit_length()-x.denominator.bit_length()
    v=x/F(2)**k
    if v<1: k-=1;v*=2
    return add(log_reduced(v),scale(LOG2,k))


LOG2=log_reduced(F(2))
LN10=ln(F(10))
MAG=(5/LN10[1],5/LN10[0])


def mag(x):return mul(MAG,ln(F(x)))


def root(x):
    n=math.isqrt(x.numerator*GRID**2//x.denominator)
    return F(n,GRID),F(n+1,GRID)


@lru_cache(maxsize=16000)
def exp_minus(x):
    """Enclose exp(-x) with an alternating series and directed squaring."""
    check(x>=0,'Expected a nonnegative exponential argument.')
    k=0
    while x>F(1,2):
        x/=2;k+=1
    term=total=F(1)
    for j in range(1,36):
        term*=-x/j
        total+=term
    lo=math.floor(GRID*total);hi=math.ceil(GRID*(total-term*x/36))
    for _ in range(k):
        lo=lo*lo//GRID;hi=ceil_div(hi*hi,GRID)
    return F(lo,GRID),F(hi,GRID)


def slope_support(totals,K,den):
    """Bound the weighted predictions over every positive K-Lipschitz log H."""
    amount=sum(totals.values())
    check(amount>=0,'The H0 constraint has the wrong sign.')
    value=F(amount,den)*(25+mag(F('299792.458')/73)[1])
    prev=F();suffix=amount
    for z,wi in sorted(totals.items()):
        a,b=exp_minus(K*z)
        flo,fhi=(1-b)/K,(1-a)/K
        fmag=(mag(flo)[0],mag(fhi)[1])
        value+=scale(fmag,F(wi,den))[1]
        value+=F(max(0,suffix),den)*MAG[1]*K*(z-prev)
        prev=z;suffix-=wi
    return value


def table():
    with (DATA/'pantheon_plus.dat').open() as f:
        fields=f.readline().split()
        indices=[fields.index(s) for s in ['IS_CALIBRATOR','zHD','zHEL','m_b_corr','CEPH_DIST']]
        out=[]
        for line in f:
            p=line.split()
            cal,z,hel,m,cep=[F(p[i]) for i in indices]
            out.append((int(cal),z,hel,m,cep))
    return out


def cov_integer(s):
    a,period,b=s.strip().partition('.')
    check(period=='.' and len(b)<=8 and b.isdigit(),'Covariance precision changed.')
    return (-1 if a.startswith('-') else 1)*(abs(int(a))*10**8+int(b.ljust(8,'0')))


def variances(raw, selection, vectors):
    """Use the exact printed decimals. The antisymmetric part cancels in w C w."""
    full=[]
    for ws in vectors:
        perm=iter(ws)
        full.append([next(perm) if use else 0 for use in selection])
    totals=[0]*len(full)
    with (DATA/'pantheon_plus_cov.txt').open() as f:
        n=int(f.readline());check(n==len(raw),'Unexpected covariance size.')
        for i in range(n):
            row=[cov_integer(f.readline()) for _ in range(n)]
            for j,w in enumerate(full):
                if w[i]: totals[j]+=w[i]*sum(a*b for a,b in zip(row,w))
        check(not f.read().strip(),'Extra covariance entries.')
    return totals


def bao():
    raw=[r.split() for r in (DATA/'mean.txt').read_text().splitlines() if r and r[0]!='#']
    cc=[[F(x) for x in r.split()] for r in (DATA/'cov.txt').read_text().splitlines() if r and r[0]!='#']
    check(all(cc[i][j]==cc[j][i] for i in range(len(cc)) for j in range(len(cc))),'Asymmetric BAO covariance.')
    schur=[r.copy() for r in cc]
    for i in range(len(cc)):
        check(schur[i][i]>0,'BAO covariance is not positive definite.')
        for j in range(i+1,len(cc)):
            for k in range(i+1,len(cc)):
                schur[j][k]-=schur[j][i]*schur[i][k]/schur[i][i]
    idx=[i for i,v in enumerate(raw) if v[2]=='DM_over_rs']
    for i in idx:
        for j in idx:
            if i!=j:check(cc[i][j]==0,'Transverse covariance is not diagonal.')
    return [(F(raw[i][0]),F(raw[i][1]),cc[i][i]) for i in idx]


def scalar_lower(y,v,u):
    """Minimize (b-y)^2/v + 2u[25 + 5 log10(145 b)] over b >= y/2."""
    if not u: return F(0)
    disc=add((y*y,y*y),scale(MAG,-4*u*v))
    check(disc[0]>0,'The quadratic root is outside this certificate branch.')
    lo=(y+root(disc[0])[0])/2
    hi=(y+root(disc[1])[1])/2
    sq=square((lo-y,hi-y))[0]/v
    m=(mag(145*lo)[0]+25,mag(145*hi)[1]+25)
    return sq+scale(m,2*u)[0]


def rebuild():
    for name,expected in HASH.items():check(digest(DATA/name)==expected,'Input hash mismatch: '+name)
    raw=table()
    select=[bool(c or z>F('.01')) for c,z,_,_,_ in raw]
    sn=[r for r,use in zip(raw,select) if use]
    data=bao()
    weights=json.loads((HERE/'dual_weights.json').read_text())
    weights.update(json.loads((HERE/'slope_weights.json').read_text()))
    names=ORDER+SLOPES
    ww=[weights[k]['sn'] for k in names]
    for k in names:
        w=weights[k]
        check(type(w['denominator']) is int and w['denominator']>0 and
              len(w['sn'])==len(sn) and len(w['bao'])==(0 if k=='sn' else len(data)) and
              all(type(x) is int for x in w['sn']+w['bao']),'Invalid projection weights.')
    var=variances(raw,select,ww)
    models={};bounds={}
    for i,key in enumerate(names):
        w=weights[key];den=w['denominator']; ws=w['sn'];wb=w['bao']
        totals=defaultdict(int); sumcal=0; yy=F(0)
        for wi,(c,z,hel,m,cep) in zip(ws,sn):
            if c:
                sumcal+=wi;yy+=wi*(m-cep)
            else:
                totals[z]+=wi
                yy+=wi*m+scale(mag(1+hel),-wi)[0]
        for wi,(z,y,v) in zip(wb,data):totals[z]+=wi
        if key in SLOPES:
            check(sum(ws)==0 and sum(wb)>=0,'Calibration or ruler condition failed.')
            support=slope_support(totals,F(key[1:].replace('p','.')),den)
        else:
            check(sumcal==sum(wb),'Calibration nuisance does not cancel.')
            check(sum(wb)>=0 if key=='fixed' else sum(wb)==0,'Sound-horizon sign failed.')
            cumulative=0
            for z in sorted(totals):
                cumulative+=totals[z];check(cumulative>=0,'Distance ordering failed.')
            check(cumulative==0,'Distance intercept does not cancel.')
            support=F()
        a=2*yy/den-F(var[i],den**2*10**8)
        b=sum((scalar_lower(y,v,F(wi,den)) for wi,(_,y,v) in zip(wb,data)),F())
        ia,ib=math.floor(a*UNIT),math.floor((b-2*support)*UNIT)
        bound=F(ia+ib,UNIT)
        if wb:
            # If any b is below half its datum, this separate, additive bound applies.
            gate=bounds['sn']+min(y*y/(4*v) for _,y,v in data)
            check(gate>=bound,'The exterior branch fails.')
        bounds[key]=bound
        # Unknowns are UNIT times the two chi-square costs and the cancellation term.
        # The auxiliary equality copies the SN cost and gives a nonzero dual weight.
        models[key]={'kind':'lifted-linear-v1','domain':'flat-distance-order-'+key,
             'input_sha256':HASH,'weight_sha256':digest(HERE/
                 ('slope_weights.json' if key in SLOPES else 'dual_weights.json')),
             'chi2_unit_denominator':str(UNIT),'A':[['1','0','0','-1']],
             'd':['0'],'radii':['0'],'epsilon':'0','error_set':'box',
             'v':['0','1','0','1'],'B':[['-1','0','-1','0'],['0','-1','1','0']],
             'g':[str(-ia),str(-ib)],'nonnegative':[False]*4}
    return models,bounds


def run(generate=False):
    models,bounds=rebuild()
    path=HERE/'slope_bounds.json'
    table={k:{'lower_chi2':float(bounds[k]),'rational':[str(bounds[k].numerator),
           str(bounds[k].denominator)]} for k in SLOPES}
    if generate: path.write_text(json.dumps(table,indent=2)+'\n')
    check(json.loads(path.read_text())==table,'The slope bound table differs.')
    for key in BRANCHES:
        model=models[key]
        mp,cp=(HERE/(key+'_'+s+'.json') for s in ('model','certificate'))
        encoded=(json.dumps(model,separators=(',',':'))+'\n').encode()
        # A negative unit weight eliminates the auxiliary equality.
        cert={'schema':'StarcreamCertificate/v1','kind':'lower',
              'model_sha256':hashlib.sha256(encoded).hexdigest(),
              'claim':[str(int(bounds[key]*UNIT)),'1'],'w':['-1'],'multipliers':['1','1']}
        if generate:
            mp.write_bytes(encoded)
            cp.write_text(json.dumps(cert,indent=2)+'\n')
        check(mp.read_bytes()==encoded,'Physical model mismatch.')
        check(json.loads(cp.read_text())==cert,'Certificate mismatch.')
        print(key, 'admitted lower bound', str(bounds[key]), float(bounds[key]))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--generate',action='store_true')
    run(p.parse_args().generate)
