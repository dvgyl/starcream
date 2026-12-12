"""Pre-event detector-area proofs. Use Python 3.12 with Astropy and NumPy.

Run this file with ROOT SCENARIO OUTPUT. Use 'near' or 'archive' for SCENARIO.
Use 'wide' with one more argument, the independent weights JSON. A final
optional argument for 'wide' supplies an alternative frozen 30-node scene.
The adjacent C++17 source is compiled in a temporary directory.

The exact detector-budget calculation follows independent_optical_bounds.py
from the third pre-event research round. This replay imports no project code.
"""
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
import ctypes as ct
import hashlib
import json
import math
import subprocess
import sys
import tempfile

import numpy as np
from astropy.io import fits

if not __debug__:
    raise RuntimeError('Keep assertions enabled.')
root=Path(sys.argv[1]).resolve()
scenario=sys.argv[2]
target=Path(sys.argv[3])
assert scenario in ('archive','wide','near')
assert len(sys.argv) in ((5,6) if scenario=='wide' else (4,))
records=root/'pre-hackathon-research/second-round/records'
base=root/'datasets/cowls/M25/COSJ100018+022138/F277W'
source=Path(__file__)
cpp=source.with_suffix('.cpp')
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
hashed={p.name:digest(p) for p in (source,cpp)}
def ingest(path):
    hashed[path.name]=digest(path)
    return json.loads(path.read_bytes())
def array(name):
    path=base/(name+'.fits')
    hashed[path.name]=digest(path)
    assert hashed[path.name]==extended['raw_sha256']['F277W/'+path.name]
    return fits.getdata(path).astype(float).tolist()

extended=ingest(records/'lensing-extended-aperture.json')
data=extended['measurements']
pairs=extended['pairs']
assert extended['parameters']==[-.029,.08,.128,-.253,.4035608056006097,-.1777856049171243,
                                 .02095511620674982,-.0320002439118,-.01593327260276]
assert pairs==[[33,34],[34,35],[57,58],[68,69],[81,82],[71,72],[104,105],[105,106]]
scale=10**10
unit=10**9
obs=array('data')
kernel=array('psf_71x71')
assert len(obs)==209 and all(len(row)==209 for row in obs)
assert len(kernel)==71 and all(len(row)==71 for row in kernel)
offset={tuple(v):k for k,v in enumerate(data['offsets'])}
assert len(data['offsets'])==len(offset)==6680
assert all(i*i+j*j<=2500 for i,j in offset)
radii=data['radii']
floors=data['systematic_floor']
assert len(radii)==6688 and len(floors)==6680 and min(floors)>0 and min(radii)>0
assert all(type(a) is int for k in ('radii','systematic_floor','data_lo','data_hi') for a in data[k])

def differences(values):
    return values+[values[i]-values[j] for i,j in pairs]
samples=[]
allowance=[]
for k,(i,j) in enumerate(data['offsets']):
    y,x=i+104,j+104
    d=Q(obs[y][x])
    grad=max(abs(d-Q(obs[y+u][x+v])) for u,v in [(1,0),(-1,0),(0,1),(0,-1)])
    samples.append(d)
    allowance.append(Q(2,25)+grad/10)
    assert floors[k]<=unit*allowance[k]
assert all(l<=unit*v<=h for l,v,h in zip(data['data_lo'],differences(samples),data['data_hi'],strict=True))

# All kernel samples share an exact power-of-two denominator.
den=max(f.as_integer_ratio()[1] for row in kernel for f in row)
psf=[(35-i,35-j,int(f*den)) for i,row in enumerate(kernel) for j,f in enumerate(row) if f]
ksum=sum(k for i,j,k in psf)
assert ksum>0 and sum(k<0 for i,j,k in psf)==349
assert all(Q(int(f*den),den)==Q(f) for row in kernel for f in row)

# The maximum widths also control which tent branches can be linearized.
witnesses=[]
if scenario=='near':
    centre=[403560,-177800]
    max_b,max_g,curvature=2000,2000,26
    boxes=[(0,0),(1,15),(500,500),(1000,1000),(1500,1500),(2000,2000)]
    factor=1.
    a=extended['fits'][1]
    assert a['N']==24 and a['name']=='near' and a['x_denominator']==scale
    padded=[]
    for k,v in a['x_nonzero']:
        assert 0<=k<=589
        k=(k//24+3)*30+(k%24+3) if k<576 else k-576+900
        padded.append([k,v])
    point=dict(x_nonzero=padded,systematic_h=[10*h for h in a['h']],denominator=scale)
    original_size=24
else:
    centre=[1200000,-178000]
    original_size=30
    if len(sys.argv)==6:
        alt=ingest(Path(sys.argv[5]))
        point=alt.get('scene',alt)
    else:
        joint=ingest(records/'lensing-joint-refit.json')
        assert joint['reference_sha256']==hashed['lensing-extended-aperture.json']
        point=joint['scene']
    if scenario=='archive':
        max_b,max_g,curvature=140,150,72
        boxes=[(0,0),(1,1),(2,4),(5,10),(6,12),(7,14),(10,10),(11,11),(20,40),
               (40,40),(50,50),(52,52),(60,120),(63,126),(65,130),(100,100),
               (110,110),(120,120),(140,140)]
        factor=.25
        for tag in ('exact','four'):
            a=ingest(records/('lensing-common-rays-'+tag+'-16.json'))
            assert a['extended_sha256']==hashed['lensing-extended-aperture.json']
            witnesses.append((a['witness'],a['new_offsets'],a['levels'][0]['projection']))
    else:
        max_b,max_g,curvature=250,500,72
        boxes=[(0,0),(5,10),(10,10),(20,40),(40,40),(50,100),(100,100),(140,140),
               (150,200),(200,300),(250,500)]
        factor=.5
        weights_record=ingest(Path(sys.argv[4]))
        for n in (0,2):
            a=weights_record['budgets'][n]
            w=dict(N=28,free=False,cap=32,w=a['weights'],w8=a['pair_weights'])
            witnesses.append((w,a['new_offsets'],dict(a,w_sum=a['weight_sum'])))

# Fold differences into direct weights only for the signal, systematic errors
# and convolution. Each difference keeps its own statistical radius.
back=defaultdict(lambda:[0,0])
results=[]
for task,(w,new,old) in enumerate(witnesses):
    assert (w['cap'],w['free'],w['N'])==(32,False,28)
    direct={(i,j):v for i,j,v in w['w']}
    assert len(direct)==len(w['w']) and all(type(v) is int for v in direct.values())
    assert sorted([i,j] for i,j in direct if offset[i,j]>=588)==new
    folded=defaultdict(int,direct)
    stat=sum(abs(v)*radii[offset[p]] for p,v in direct.items())
    for k,(v,(i,j)) in enumerate(zip(w['w8'],pairs,strict=True)):
        assert type(v) is int
        stat+=abs(v)*radii[6680+k]
        folded[tuple(data['offsets'][i])]+=v
        folded[tuple(data['offsets'][j])]-=v
    signal=sum(samples[offset[p]]*v for p,v in folded.items())
    err=sum(allowance[offset[p]]*abs(v) for p,v in folded.items())
    for (i,j),v in folded.items():
        if v:
            for u,t,k in psf:
                back[i+u,j+t][task]+=v*k
    wsum=sum(folded.values())
    assert wsum==sum(direct.values())<=0
    budget=dict(w_sum=wsum,signal=math.floor(signal*unit/scale),stat=math.ceil(Q(stat,scale)),
                systematic=math.ceil(err*unit/scale),sky=math.ceil(Q(-15000000*wsum,scale)))
    assert all(old[k]==v for k,v in budget.items())
    assert sum(v[task] for v in back.values())==wsum*ksum
    results.append(dict(extra_pixels=new,budget=budget,direct_weights=w['w'],pair_weights=w['w8'],
                        folded_weight_norm=sum(map(abs,folded.values()))))

def iv(r):
    d=float(r)
    low=math.nextafter(d,-math.inf) if d>r else d
    high=math.nextafter(d,math.inf) if d<r else d
    assert Q(low)<=r<=Q(high)
    return [low,high]

# Preserve exact decimals for the continuous lens.
fixed=['-0.029','0.08','-0.0320002439118','-0.01593327260276','0.02095511620674982']
params=list(map(Q,fixed))+[Q(k,10**6) for k in centre]
settings=np.asarray([v for k in params for v in iv(k)]+[max_b,max_g,curvature])
weights=np.zeros((171**2,2,2))
for (i,j),v in back.items():
    assert max(abs(i),abs(j))<=85
    weights[(i+85)*171+j+85]=[iv(Q(w,ksum*scale)) for w in v]
amp=np.zeros(914,dtype=np.int64)
assert point['denominator']==scale
for k,v in point['x_nonzero']:
    assert 0<=k<=913 and amp[k]==0 and type(v) is int
    assert abs(v)<2**53 and (k==913 or v>=0)
    amp[k]=v
amplitude=sum(map(int,amp[:913]))
sky=int(amp[913])
assert amplitude<=32*scale and sky>=-150000000
sh=point['systematic_h']
assert len(sh)==6680 and all(type(v) is int for v in sh)
sysrat=max(Q(abs(v),10*r) for v,r in zip(sh,floors,strict=True))
assert sysrat<=1
shifts=differences([h+sky for h in sh])
kweights=np.asarray([iv(Q(int(v*den),ksum)) for row in kernel for v in row])
indices=np.asarray([(i+85)*171+j+85 for i,j in data['offsets']],dtype=np.int64)

with tempfile.TemporaryDirectory() as folder:
    path=Path(folder)/'area.so'
    subprocess.run(['clang++','-std=c++17','-O3','-ffp-contract=off','-fno-fast-math',
                    '-shared','-fPIC',str(cpp),'-o',str(path)],check=True)
    lib=ct.CDLL(str(path))
P=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
T=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib.integrate.argtypes=[T,T,P,T,P,ct.c_double,ct.c_int,T,P,T]
lib.integrate.restype=None

# Locate the Legendre roots with exact sign tests. The floating guesses
# determine only the starting intervals. Bound each weight at its own root.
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
print('Checked the foreground and detector inputs.',flush=True)
out=np.zeros((784*2+6680,11))
stats=np.zeros(61,dtype=np.int64)
diag=np.zeros(4)
lib.integrate(settings,weights,amp,kweights,indices,factor,1,out,stats,diag)
assert all(stats[k]==4*(stats[k-1]-stats[20+k-1]-stats[40+k-1]) for k in range(1,20))
assert stats[0]==171**2 and stats[60]>0
assert sum(int(stats[20+i]+stats[40+i]) * 4**(13-i) for i in range(14))==171**2*4**13
# The detector-plane location of the lens centre is inside one pixel.
assert -Q(3,2)<(Q(fixed[0])+Q(fixed[2]))/Q(3,50)<-Q(1,2)
assert Q(1,2)<(Q(fixed[1])+Q(fixed[3]))/Q(3,50)<Q(3,2)
if scenario!='near':
    assert 12<diag[0]<=diag[1]<13 and 29<diag[2]<=diag[3]<31
print('Integrated',sum(map(int,stats[:20])),'squares.',flush=True)

# Convert all model bounds to directed integers for the final comparisons.
D=1<<60
def convert(values):
    return [math.floor(v*D) if j in (0,2,4) else math.ceil(v*D) for j,v in enumerate(values)]
def subtract(a,b):
    return [a[j]-b[j^1] if j<6 else a[j]+b[j] for j in range(len(a))]
def add_rows(values):
    return values+[subtract(values[i],values[j]) for i,j in pairs]
def enclosure(a,b,g):
    cost=(max(-a[2],a[3])+a[6])*b+(max(-a[4],a[5])+a[7])*g
    cost+=a[8]*b*b+a[9]*b*g+a[10]*g*g
    return a[0]-cost,a[1]+cost
def ceiling(n,d):
    return -(-n//d)
def ratio(q):
    return dict(numerator=q.numerator,denominator=q.denominator,upper_ppm=ceiling(q.numerator*10**6,q.denominator))

models=[convert(a) for a in out.tolist()]
assert all(a[0]<=a[1] and a[2]<=a[3] and a[4]<=a[5] and min(a[6:])>=0 for a in models)
fronts=[[convert(a) for a in group] for group in fg.tolist()]
fit=add_rows(models[1568:])
light=[add_rows(a[26:]) for a in fronts]
for t,r in enumerate(results):
    r['source']=models[784*t:784*(t+1)]
    r['foreground']=[a[13*t:13*(t+1)] for a in fronts]

def exclusion(record,b,g,mode):
    budget=record['budget']
    bounds=[enclosure(a,b,g)[1] for a in record['source']]
    bounds.extend(v for u,v in record['foreground'][mode])
    upper=[ceiling(v*unit,D) for v in bounds]
    assert len(upper)==797
    peak=max(0,max(upper))
    gap=budget['signal']-budget['stat']-budget['systematic']-budget['sky']-1-32*peak
    return dict(peak=peak,column=upper.index(peak) if peak else None,gap=gap)

def positive(b,g,mode):
    largest=Q(-1)
    slack=None
    failed=[]
    for i,(row,(a,z),t,dlo,dhi,r) in enumerate(zip(fit,light[mode],shifts,data['data_lo'],
                                                    data['data_hi'],radii,strict=True)):
        l,h=enclosure(row,b,g)
        worst=max((h+z)*scale+D*(t-10*dlo),D*(10*dhi-t)-(l+a)*scale)
        limit=10*D*r
        if worst*largest.denominator>largest.numerator*limit:
            largest=Q(worst,limit)
            index=i
        if slack is None or limit-worst<slack:
            slack=limit-worst
            minimum=i
        if worst>limit:
            failed.append(i)
    return dict(checked=6688,largest_statistical=ratio(largest),worst_row=index,
                minimum_slack=slack,minimum_row=minimum,slack_denominator=D*scale,failed_rows=failed)

tests=[]
for b,g in boxes:
    assert 0<=b<=max_b and 0<=g<=max_g
    task=dict(half_width_micro=[b,g],foreground=[])
    for mode in range(2):
        neg=[exclusion(r,b,g,mode) for r in results]
        pos=positive(b,g,mode)
        task['foreground'].append(dict(exclusion=neg,fit=pos))
        print(b,g,mode,[n['gap'] for n in neg],pos['largest_statistical']['upper_ppm'],len(pos['failed_rows']))
    tests.append(task)
result=dict(scope='Pre-event research on uniform detector-area integrals. The same scene, sky and shifts apply in each positive test. Use the stored statistical radii and systematic floors. A nonpositive gap or a failed row leaves that test open. No statistical coverage or physical inference follows.',
            scenario=scenario,inputs_sha256=hashed,centre_micro=centre,max_half_width_micro=[max_b,max_g],
            units='Use 10^9 for signals and gaps. Use 10^10 for weights, amplitudes, sky and shifts. Use 10^6 for lens coordinates. Use 2^60 for model coefficients, including foreground bounds.',
            core_radius_arcsec=['0','0.0001'],foreground_order=['25 samples, exact and binary64','uniform detector area'],
            gaussian_points_per_axis=order[1].tolist(),gaussian_mean_error_bound='2e-11',
            source_columns=['centre_low','centre_high','b_low','b_high','g_low','g_high','error_b','error_g','error_bb','error_bg','error_gg'],
            foreground_columns=['low','high'],model_denominator=D,tests=tests,
            integration=dict(curvature_numerator=curvature,refinement_factor=factor,visited=stats[:20].tolist(),
                             accepted=stats[20:40].tolist(),empty=stats[40:60].tolist(),
                             full_hat_cells_at_minus1_plus1=int(stats[60]),full_hat_cell_area_denominator=4**13,
                             row_then_column_at_minus8_plus28_nano=[math.floor(Q(v)*unit) if i%2==0 else math.ceil(Q(v)*unit)
                                                                   for i,v in enumerate(diag.tolist())]),
            exclusions=results,scene=dict(N=original_size,amplitude_sum=amplitude,sky=sky,
                            systematic=ratio(sysrat),source=fit[:6680],foreground=[a[:6680] for a in light]))
with target.open('x') as file:
    json.dump(result,file,separators=(',',':'),allow_nan=False)
    file.write('\n')
