"""Run with ROOT AREA_RECORD OUTPUT. This checks the seven midpoint rules.

Use an area record for the same fixed scene and the two foreground means.
All finite source samples in this calculation use the exact decimal lens.
The script reuses the stored foreground enclosures. See AREA_PROOF.md.
"""
from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256
import ctypes as ct
import math
import json
import subprocess
import sys
import tempfile

import numpy as np
from astropy.io import fits

if not __debug__:
    raise RuntimeError('Enable assertions.')
root,area_file,target=map(Path,sys.argv[1:])
source=Path(__file__).resolve()
cpp=source.with_suffix('.cpp')
common=cpp.with_name('continuous_area.cpp')
research=root/'pre-hackathon-research'
second=research/'second-round/records'
base=root/'datasets/cowls/M25/COSJ100018+022138/F277W'
def sha(path):
    return sha256(path.read_bytes()).hexdigest()
def load(path):
    return json.loads(path.read_bytes())
area=load(area_file)
hashes=area['inputs_sha256']
D=2**60
W=10**10
assert area['model_denominator']==D and area['core_radius_arcsec']==['0','0.0001']
assert hashes[common.name]==sha(common)
ref=second/'lensing-extended-aperture.json'
assert hashes[ref.name]==sha(ref)
e=load(ref)
data=e['measurements']
pairs=e['pairs']
assert len(pairs)==8 and len(data['offsets'])==6680
inputs={p.name:sha(p) for p in (source,cpp,common,area_file,ref)}
amp=np.zeros(914,dtype=np.int64)
N=area['scene']['N']
if N==24:
    scene=e['fits'][1]
    assert scene['N']==24 and scene['x_denominator']==W
    shifts=[10*v for v in scene['h']]
    assert area['centre_micro']==[403560,-177800]
    boxes=[(0,0),(1,15),(500,500),(1000,1000),(1500,1500),(2000,2000)]
elif N==30:
    p=research/'fourth-round/records/wide/trial1.json' if 'trial1.json' in hashes else second/'lensing-joint-refit.json'
    assert hashes[p.name]==sha(p)
    inputs[p.name]=sha(p)
    scene=load(p)['scene']
    assert scene['denominator']==W
    shifts=scene['systematic_h']
    assert area['centre_micro']==[1200000,-178000]
    boxes=[tuple(x['half_width_micro']) for x in area['tests']]
else:
    raise ValueError('Use a known source size.')
for k,v in scene['x_nonzero']:
    assert 0<=k<=N*N+13 and (k==N*N+13 or v>=0)
    d=(30-N)//2
    j=(k//N+d)*30+k%N+d if k<N*N else k-N*N+900
    assert amp[j]==0 and abs(v)<2**53
    amp[j]=v
assert area['scene']['amplitude_sum']==sum(map(int,amp[:913]))<=32*W
assert area['scene']['sky']==int(amp[913])>=-150000000
def append_pairs(a):
    return a+[a[i]-a[j] for i,j in pairs]
def ratio(q):
    return dict(numerator=q.numerator,denominator=q.denominator,upper_ppm=math.ceil(q*10**6))
sysrat=max(Q(abs(v),10*r) for v,r in zip(shifts,data['systematic_floor'],strict=True))
assert sysrat<=1 and ratio(sysrat)==area['scene']['systematic']
corrections=append_pairs([v+int(amp[913]) for v in shifts])
def iv(q):
    x=float(q)
    l=math.nextafter(x,-math.inf) if x>q else x
    h=math.nextafter(x,math.inf) if x<q else x
    assert Q(l)<=q<=Q(h)
    return [l,h]
path=base/'psf_71x71.fits'
assert hashes[path.name]==sha(path)
inputs[path.name]=sha(path)
psf=list(map(Q,fits.getdata(path).astype(float).ravel().tolist()))
assert len(psf)==5041 and sum(psf)>0 and sum(v<0 for v in psf)==349
total=sum(psf)
kernel=np.asarray([iv(v/total) for v in psf])
indices=np.asarray([(i+85)*171+j+85 for i,j in data['offsets']],dtype=np.int64)
fixed=['-0.029','0.08','-0.0320002439118','-0.01593327260276','0.02095511620674982']
params=list(map(Q,fixed))+[Q(k,10**6) for k in area['centre_micro']]
mb,mg=area['max_half_width_micro']
settings=np.asarray([v for k in params for v in iv(k)]+[mb,mg,area['integration']['curvature_numerator']])
out=np.zeros((7,6680,11))
counts=np.zeros(16,dtype=np.int64)
P=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
T=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
with tempfile.TemporaryDirectory() as folder:
    path=Path(folder)/'midpoints.so'
    subprocess.run(['clang++','-std=c++17','-O3','-ffp-contract=off','-fno-fast-math',
                    '-shared','-fPIC',str(cpp),'-o',str(path)],check=True)
    lib=ct.CDLL(str(path))
lib.sample_grids.argtypes=[T,P,T,P,T,P]
lib.sample_grids.restype=None
lib.sample_grids(settings,amp,kernel,indices,out,counts)
assert counts[0]==171**2
assert all(counts[k+1]==4*(counts[k]-counts[k+8]) for k in range(7))
print('Midpoint visits',counts.tolist(),flush=True)
def model_row(values):
    a=[math.floor(x*D) if i in (0,2,4) else math.ceil(x*D) for i,x in enumerate(values)]
    assert a[0]<=a[1] and a[2]<=a[3] and a[4]<=a[5] and min(a[6:])>=0
    return a
def difference(a,b):
    return [a[j]-b[j^1] if j<6 else a[j]+b[j] for j in range(len(a))]
def rows(x):
    return x+[difference(x[i],x[j]) for i,j in pairs]
def enclosure(a,b,g):
    err=(max(-a[2],a[3])+a[6])*b+(max(-a[4],a[5])+a[7])*g+a[8]*b*b+a[9]*b*g+a[10]*g*g
    return a[0]-err,a[1]+err
front=[rows(a) for a in area['scene']['foreground']]
assert len(front)==2
levels=[]
for j,values in enumerate(out):
    model=rows([model_row(row) for row in values.tolist()])
    digest=sha256(json.dumps(model,separators=(',',':')).encode()).hexdigest()
    level=dict(side=2**(j+1),source_integer_rows_sha256=digest,tests=[])
    for b,g in boxes:
        assert 0<=b<=mb and 0<=g<=mg
        test=dict(half_width_micro=[b,g],foreground=[])
        for light in front:
            slack=[]
            ratios=[]
            for v,(fl,fh),t,l,h,r in zip(model,light,corrections,data['data_lo'],data['data_hi'],data['radii'],strict=True):
                a,z=enclosure(v,b,g)
                worst=max((z+fh)*W+D*(t-10*l),D*(10*h-t)-(a+fl)*W)
                ratios.append(Q(worst,10*D*r))
                slack.append(10*D*r-worst)
            index=ratios.index(max(ratios))
            bad=[n for n,v in enumerate(slack) if v<0]
            test['foreground'].append(dict(worst_row=index,largest_statistical=ratio(ratios[index]),
                                        minimum_row=slack.index(min(slack)),minimum_slack=min(slack),
                                        slack_denominator=D*W,failed_rows=bad,checked=len(slack)))
        level['tests'].append(test)
    levels.append(level)
    print(level['side'],[[f['largest_statistical']['upper_ppm'] for f in x['foreground']] for x in level['tests']],flush=True)
result=dict(scope='Uniform midpoint source grids. Exact decimal geometry and core radius interval as in the linked area record. The source samples use real functions. Both stored foreground enclosures are inputs. A failed endpoint test leaves feasibility open.',
            inputs_sha256=inputs,centre_micro=area['centre_micro'],core_radius_arcsec=area['core_radius_arcsec'],
            max_half_width_micro=[mb,mg],foreground_order=area['foreground_order'],N=N,systematic=ratio(sysrat),
            amplitude_sum=area['scene']['amplitude_sum'],sky=int(amp[913]),weight_denominator=W,
            visited=counts[:8].tolist(),pruned=counts[8:].tolist(),levels=levels)
with target.open('x') as f:
    json.dump(result,f,indent=2)
    f.write('\n')
