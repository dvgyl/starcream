"""Check two near-catalogue dual vectors at half the systematic allowances.

Use ROOT WEIGHTS OUTPUT with two trial indices. The fifth-round interval
programs provide the spatial integrator and optional exact midpoint pass.
"""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import argparse
import ctypes as ct
import json
import math
import subprocess
import tempfile
import numpy as np
from astropy.io import fits
if not __debug__:
    raise RuntimeError('Keep assertions enabled.')
ap=argparse.ArgumentParser()
ap.add_argument('root',type=Path)
ap.add_argument('input',type=Path)
ap.add_argument('output',type=Path)
ap.add_argument('--indices',type=int,nargs=2,default=[0,5])
ap.add_argument('--half-width',type=int,default=2000)
ap.add_argument('--factor',type=float,default=1.)
ap.add_argument('--midpoints',action='store_true')
args=ap.parse_args()
assert not args.output.exists()
R=args.root/'pre-hackathon-research'
C=R/'fifth-round/research-only'
cpp=C/'midpoint_dual.cpp'
common=C/'continuous_area.cpp'
extended=R/'second-round/records/lensing-extended-aperture.json'
base=args.root/'datasets/cowls/M25/COSJ100018+022138/F277W'
def digest(path):
    return sha256(path.read_bytes()).hexdigest()
def read(path):
    return json.loads(path.read_bytes())
def iv(r):
    d=float(r)
    low=math.nextafter(d,-math.inf) if d>r else d
    high=math.nextafter(d,math.inf) if d<r else d
    assert Q(low)<=r<=Q(high)
    return [low,high]
files={p.name:digest(p) for p in (cpp,common,Path(__file__),args.input,extended)}
e=read(extended)
m=e['measurements']
pairs=e['pairs']
assert len(m['offsets'])==6680 and len(pairs)==8
offset={tuple(p):i for i,p in enumerate(m['offsets'])}
def raw(name):
    path=base/name
    files[name]=digest(path)
    assert files[name]==e['raw_sha256']['F277W/'+name]
    return fits.getdata(path).astype(float).tolist()
obs=raw('data.fits')
psf=raw('psf_71x71.fits')
den=max(f.as_integer_ratio()[1] for row in psf for f in row)
taps=[(35-i,35-j,int(f*den)) for i,row in enumerate(psf) for j,f in enumerate(row)]
total=sum(w for i,j,w in taps)
assert len(taps)==5041 and total>0 and sum(w<0 for i,j,w in taps)==349
back=defaultdict(lambda:[0,0])
W=10**10
U=10**9
D=2**60
vectors=read(args.input)['trials']
projections=[]
for t,n in enumerate(args.indices):
    record=vectors[n]
    assert record['cap']==32 and record['systematic']==.5
    direct={(i,j):w for i,j,w in record['weights']}
    assert len(direct)==len(record['weights'])
    assert all(type(w) is int for w in direct.values())
    folded=defaultdict(int,direct)
    stat=sum(abs(w)*m['radii'][offset[p]] for p,w in direct.items())
    for k,(v,(i,j)) in enumerate(zip(record['pair_weights'],pairs,strict=True)):
        assert type(v) is int
        stat+=abs(v)*m['radii'][6680+k]
        folded[tuple(m['offsets'][i])]+=v
        folded[tuple(m['offsets'][j])]-=v
    wsum=sum(folded.values())
    assert wsum==sum(direct.values())<=0 and (not record['free'] or wsum==0)
    signal=Q(0)
    syserr=Q(0)
    for (i,j),w in folded.items():
        if not w:
            continue
        y,x=104+i,104+j
        v=Q(obs[y][x])
        grad=max(abs(v-Q(obs[y+p][x+q])) for p,q in [(0,1),(0,-1),(1,0),(-1,0)])
        signal+=v*w
        syserr+=abs(w)*(Q(2,25)+grad/10)
        for p,q,u in taps:
            back[i+p,j+q][t]+=w*u
    assert sum(v[t] for v in back.values())==wsum*total
    a=math.floor(signal*U/W)
    b=math.ceil(Q(stat,W))
    f=math.ceil(syserr*U/W)
    c=math.ceil(syserr*U/(2*W))
    d=math.ceil(Q(-15000000*wsum,W))
    budget=dict(weight_sum=wsum,signal=a,stat=b,systematic_half=c,systematic_full=f,sky=d,required=a-b-c-d-1)
    projections.append(dict(input_index=n,weights=record['weights'],pair_weights=record['pair_weights'],
                            budget=budget,levels=[]))
weights=np.zeros((171**2,2,2))
for (i,j),values in back.items():
    assert max(abs(i),abs(j))<=85
    weights[(i+85)*171+j+85]=[iv(Q(v,W*total)) for v in values]
kweights=np.asarray([iv(Q(w,total)) for i,j,w in taps])
indices=np.asarray([(i+85)*171+j+85 for i,j in m['offsets']],dtype=np.int64)
amp=np.zeros(914,dtype=np.int64)
fixed=['-0.029','0.08','-0.0320002439118','-0.01593327260276','0.02095511620674982','0.403560','-0.177800']
H=args.half_width
assert 15<=H<=10000
settings=np.asarray([v for x in fixed for v in iv(Q(x))]+[H,H,26])
with tempfile.TemporaryDirectory() as folder:
    path=Path(folder)/'lens.so'
    subprocess.run(['clang++','-std=c++17','-O3','-ffp-contract=off','-fno-fast-math',
                    '-shared','-fPIC',str(cpp),'-o',str(path)],check=True)
    lib=ct.CDLL(str(path))
P=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
T=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib.integrate.argtypes=[T,T,P,T,P,ct.c_double,ct.c_int,T,P,T]
lib.integrate.restype=None
lib.grid_projections.argtypes=[T,P,T,T,P]
lib.grid_projections.restype=None
def legendre(n,x):
    a,b=Q(1),x
    for k in range(1,n+1):
        a,b=b,((2*k+1)*x*b-k*a)/(k+1)
    return a
def quadrature(n):
    tab=[]
    last=-1
    for x0 in np.polynomial.legendre.leggauss(n)[0]:
        j=math.floor(x0*2**36)
        l,h=Q(j-2,2**36),Q(j+2,2**36)
        s=legendre(n,l)
        assert last<l<h<1 and s*legendre(n,h)<0
        for _ in range(68):
            x=(l+h)/2
            p=legendre(n,x)
            if p==0:
                l=h=x
                break
            if p*s>0: l=x
            else: h=x
        last=h
        m=abs(legendre(n-1,l))
        r=(n-1)*3**(n-1)*(h-l)
        assert m>r
        amin=0 if l*h<=0 else min(abs(l),abs(h))
        amax=max(abs(l),abs(h))
        wl=(1-amax**2)/(n*(m+r))**2
        wh=(1-amin**2)/(n*(m-r))**2
        tab.append([iv(l/2)[0],iv(h/2)[1],iv(wl)[0],iv(wh)[1]])
    assert len(tab)==n
    return tab
fact=math.factorial
def trig(first):
    x=Q(146573,100000)
    p=sum((-1)**(k//2)*x**k/fact(k) for k in range(first,29,2))
    e=x**29/fact(29)
    return [iv(p-e)[0],iv(p+e)[1]]
order=np.zeros((2,13),dtype=np.int64)
rules=np.zeros((2,13,16,4))
fsettings=[trig(0),trig(1)]
for m in range(13):
    l,h=Q(0),Q(8)
    for _ in range(80):
        x=(l+h)/2
        if (x*50)**12<300**m:l=x
        else:h=x
    fsettings.append([iv(l)[0],iv(h)[1]])
    A=Q(3,50)/(Q(46839,100000)*l)
    for n in range(2,17):
        err=2*A**(2*n)*fact(n)**3/((2*n+1)*fact(2*n)**2*2**n)
        if err<Q(2e-11):
            break
    assert err<Q(2e-11)
    order[:,m]=[5,n]
    rules[0,m,:5,:]=[iv(Q(a,5))+iv(Q(1,5)) for a in range(-2,3)]
    rules[1,m,:n,:]=quadrature(n)
fsettings=np.asarray(fsettings)
lib.foreground.argtypes=[T,T,P,P,T,P,T,P,T]
lib.foreground.restype=None
fg=np.zeros((2,6680+26,2))
binary=np.zeros((171**2,13,2),dtype=np.int64)
A,B=math.cos(1.46573),math.sin(1.46573)
widths=[.02*300**(m/12) for m in range(13)]
for k in range(171**2):
    i,j=k//171-85,k%171-85
    rr=[]
    for a in range(-2,3):
        y=.06*(i+a/5)+.0076
        for b in range(-2,3):
            x=.06*(j+b/5)+.0146
            rr.append((x*A-y*B)**2+((x*B+y*A)/.46839)**2)
    for m,width in enumerate(widths):
        if (i,j) not in back and not amp[900+m]:continue
        t=sum(math.floor(math.exp(-.5*r/(width*width))*2**52) for r in rr)
        binary[k,m]=t//25,(t+49)//25

# All exponential values above are the declared discrete samples.
# Separately enclose the exact 25-point means and the continuous foreground.
assert int(binary.min())>=0 and int(binary.max())<2**53
assert 2*Q(56,100)**55/(55*(1-Q(56,100)**2))<Q(1e-14)
assert Q(41,64)**18/fact(18)<Q(1e-18) and Q(27,10)**-40<Q(1e-16)
lib.foreground(fsettings,rules,order,binary,weights,amp,kweights,indices,fg)
print('Checked detector weights and both foregrounds.',flush=True)
out=np.zeros((2*784,11))
stats=np.zeros(61,dtype=np.int64)
diag=np.zeros(4)
lib.integrate(settings,weights,amp,kweights,indices,args.factor,0,out,stats,diag)
assert stats[0]==sum(bool(v or w) for v,w in back.values())
assert sum(int(stats[20+i]+stats[40+i])*4**(13-i) for i in range(14))==int(stats[0])*4**13
levels=[0]
grids=[out.reshape(2,784,11)]
counts=np.zeros(16,dtype=np.int64)
if args.midpoints:
    num=np.zeros((2,7,784,11))
    bounds=np.asarray([[H,H],[H,H]],dtype=np.int64)
    lib.grid_projections(settings,bounds,weights,num,counts)
    assert counts[0]==stats[0] and all(counts[k+1]==4*(counts[k]-counts[k+8]) for k in range(7))
    levels.extend([2,4,8,16,32,64,128])
    grids.extend(num.transpose(1,0,2,3))
def convert(values):
    return [math.floor(v*D) if j in (0,2,4) else math.ceil(v*D) for j,v in enumerate(values)]
def upper(a,b,g):
    x=(max(-a[2],a[3])+a[6])*b+(max(-a[4],a[5])+a[7])*g
    x+=a[8]*b*b+a[9]*b*g+a[10]*g*g
    return math.ceil(Q((a[1]+x)*U,D))
boxes=[(0,0),(1,15)]+[(k,k) for k in sorted({v for v in (20,50,100,200,250,500,750,1000,1500,2000,5000,H) if v<=H})]
for t,proj in enumerate(projections):
    d=proj['budget']
    front=[[math.ceil(Q(v)*U) for v in group[t*13:(t+1)*13,1].tolist()] for group in fg]
    proj['foreground_upper']=front
    for n,grid in zip(levels,grids,strict=True):
        models=[convert(row) for row in grid[t].tolist()]
        assert all(a[0]<=a[1] and a[2]<=a[3] and a[4]<=a[5] and min(a[6:])>=0 for a in models)
        level=dict(side=n,source=models,boxes=[])
        for b,g in boxes:
            cols=[upper(row,b,g) for row in models]
            test=dict(half_width_micro=[b,g],sizes=[])
            for size in (24,26,28):
                h=(28-size)//2
                src=[cols[28*i+j] for i in range(h,28-h) for j in range(h,28-h)]
                sizes=[]
                for y in front:
                    values=src+y
                    peak=max(0,max(values))
                    gap=d['required']-32*peak
                    sizes.append(dict(peak=peak,column=values.index(peak) if peak else None,gap=gap))
                test['sizes'].append(dict(N=size,foreground=sizes))
            level['boxes'].append(test)
        print('trial',proj['input_index'],'side',n,'gaps',[(v['half_width_micro'],[p['foreground'][1]['gap'] for p in v['sizes']]) for v in level['boxes']],flush=True)
        proj['levels'].append(level)
result=dict(scope='Pre-event area and optional midpoint inequalities near the catalogue lens. Half the systematic limits. Keep the statistical allowance fixed. Free sky when the weight sum is zero. Otherwise require sky at least -0.015. Retain cap 32. The source arrays use the 28-node frame. For N24 and N26 take its centred subarray.',
            inputs_sha256=files,centre_micro=[403560,-177800],max_half_width_micro=[H,H],model_denominator=D,
            weight_denominator=W,signal_denominator=U,core_radius_arcsec=['0','0.0001'],
            foreground_order=['Real and legacy 25-point means','Uniform area'],factor=args.factor,
            area_visited=stats[:20].tolist(),area_fallback=int(stats[60]),midpoint_visits=counts[:8].tolist(),
            projections=projections)
with args.output.open('x') as f:
    json.dump(result,f,separators=(',',':'),allow_nan=False)
    f.write('\n')
