"""Rebuild weighted 28 by 28 exclusions from four open telescope files."""
import os
for env in ('OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[env]='1'
import ctypes as ct
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import itertools
import json
import math
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile

import astropy
from astropy.io import fits
import numpy as np

UNIT=10**9
WT=10**10
DEN=6000000**2*64
G=Path(__file__).resolve().parent
RESEARCH=Path("pre-hackathon-research")
RAW=Path("datasets/cowls/M25/COSJ100018+022138/F277W")
INPUT={
    RESEARCH/"2026-12-11/lensing-research.json":"e90fbb7d50dc5769e8074258db54202ce30d89949b1c4e63ea242961e7d31f3d",
    RESEARCH/"second-round/records/lensing-extended-aperture.json":"6233610ab0dd2dcec926f951b5f806c9e32eae29307877ff8078ed79ce550463",
    RESEARCH/"second-round/records/lensing-common-rays-exact-16.json":"f3abf0b4744f8bb55ef965ebf3d5aa5728f7fbaa50e15cc4fa6882f5c783b463",
    RESEARCH/"second-round/records/lensing-common-rays-four-16.json":"144469a9366d2efafbd20ed09a4e663275c7a75720df5d60a94935593cffc917",
    RAW/"data.fits":"9633efb1b40df349972b8a6b1036a2b9630a732d726aff272eb809685505ea6c",
    RAW/"noise_map.fits":"183a6efe134b63b0999957f2d57cfb617faef1fc7f3bf37b61aed3f4231d333b",
    RAW/"mask_extra_galaxies.fits":"7e20b820561b5af57818dcd2c67f2f2c12ae91c2e74df6b24c2d8510152e467e",
    RAW/"psf_71x71.fits":"8e91eafecf4a8b2967ef7c9588b7e721f7f75bde653b94bb679432cecc9e8c59"}
WIDTHS=[(0,0),(20,40),(1,1),(2,4)]
FLAGS=['-std=c11','-Wall','-Wextra','-Werror','-O3','-fno-fast-math','-ffp-contract=off','-fPIC','-shared']
def digest(path):
    return sha256(path.read_bytes()).hexdigest()
def canonical(obj):
    return sha256(json.dumps(obj,separators=(',',':'),sort_keys=True).encode('ascii')).hexdigest()
def frac(q):
    return [str(q.numerator),str(q.denominator)]
def load(root):
    for p,d in INPUT.items():
        assert digest(root/p)==d, str(p)
    record=[json.loads((root/p).read_bytes()) for p in INPUT if p.suffix=='.json']
    images=[fits.getdata(root/p).astype(np.float64) for p in INPUT if p.suffix=='.fits']
    assert [z.shape for z in images]==[(209,209)]*3+[(71,71)]
    return record,images

def variance(a):
    # Use the unbiased sample variance. Avoid early division.
    n=len(a)
    return (n*sum(x*x for x in a)-sum(a)**2)/(n*(n-1))

def ceilroot(q):
    r=math.isqrt(q.numerator//q.denominator)
    return r+(r*r<q)
def calibration(data,good):
    i,j=np.indices(data.shape)-104
    outer=good & ((i*i+j*j)*9 > 175**2)
    values=[F(float(v)) for v in data[outer]]
    med=statistics.median(values)
    limit=2*F('1.4826')*statistics.median(abs(v-med) for v in values)
    stamps=[]
    centers=[]
    count=0
    gap=None
    for y,x in itertools.product(range(4,205,6),repeat=2):
        if not good[y,x] or not outer[y-3:y+4,x-3:x+4].all():
            continue
        count+=1
        edges=[F(float(data[y+u,x+v])) for u,v in itertools.product(range(-3,4),repeat=2) if max(abs(u),abs(v))==3]
        score=abs(sum(edges)/24-med)
        distance=abs(score-limit)
        gap=distance if gap is None else min(distance,gap)
        if score<=limit:
            stamps.append([F(float(z)) for z in data[y-2:y+3,x-2:x+3].flat])
            centers.append([y,x])
    assert len(stamps)==676
    variances=[variance(col) for col in zip(*stamps)]
    px=max(variances)
    pair=variance([r[11]-r[13] for r in stamps])
    return px,pair,{'outer_pixel_count':len(values),'ring_candidates':count,'accepted':len(stamps),
        'centres_sha256':canonical(centers),'median':frac(med),'acceptance_half_width':frac(limit),
        'minimum_distance_to_ring_cut':frac(gap),'variance_pixel':frac(px),
        'variance_pixel_location':divmod(variances.index(px),5),'variance_difference':frac(pair)}
def detector(data,noise,mask,ref,extended):
    good=(mask==0)&np.isfinite(data)&np.isfinite(noise)&(data!=-99)&(noise>0)
    vp,vd,summary=calibration(data,good)
    points=[(i,j) for i,j in itertools.product(range(-50,51),repeat=2)
        if i*i+j*j<=2500 and good[104+i,104+j]]
    def rank(p):
        i,j=p
        if i*i+j*j<9: return 3
        if i*i+j*j>196: return 2
        return 0 if i%2==0 and j%2==0 else 1
    pts=sorted(points,key=rank)
    assert len(pts)==6680 and [sum(rank(p)==k for p in pts) for k in range(4)]==[140,448,6067,25]
    pairs=[(pts.index((y,x)),pts.index((y,x+2))) for y,x in
        [(-6,-2),(-6,0),(-2,-6),(0,-6),(2,4),(0,6),(6,-2),(6,0)]]
    vals=[]; variances=[]; syslimits=[]
    for i,j in pts:
        y,x=104+i,104+j
        v=F(float(data[y,x])); vals.append(v)
        variances.append(F(float(noise[y,x]))**2)
        g=max(abs(v-F(float(data[u,w]))) for u,w in ((y-1,x),(y+1,x),(y,x-1),(y,x+1)))
        syslimits.append(F(2,25)+g/10)
    radii=[ceilroot((var+vp)*4350000000**2) for var in variances]
    for a,b in pairs:
        vals.append(vals[a]-vals[b])
        radii.append(ceilroot((variances[a]+variances[b]+vd)*3300000000**2))
    rebuilt={'offsets':[list(p) for p in pts],'data_lo':[math.floor(v*UNIT) for v in vals],
        'data_hi':[math.ceil(v*UNIT) for v in vals],'radii':radii,
        'systematic_floor':[math.floor(v*UNIT) for v in syslimits]}
    for k,v in rebuilt.items():
        assert v==extended['measurements'][k],(k,[(i,a,b) for i,(a,b) in enumerate(zip(v,extended['measurements'][k])) if a!=b][:10])
    assert [list(p) for p in pairs]==extended['pairs']==ref['geometry']['pairs']
    assert rebuilt['offsets'][:140]==ref['geometry']['offset_yx']
    assert rebuilt['offsets'][:588]==ref['dense']['offsets']
    summary.update({'detector_arrays_sha256':{k:canonical(v) for k,v in rebuilt.items()},
        'pixels':len(pts),'pairs':pairs,'matched_observation_endpoints':2*len(vals),
        'matched_statistical_radii':len(radii),'matched_systematic_floors':len(syslimits),
        'max_radius':max(radii),'systematic_formula':'2/25 + max(abs(pixel - axial neighbour))/10'})
    return (pts,pairs,vals,radii,syslimits),summary

def kernel(psf):
    assert np.isfinite(psf).all()
    zs=[float(a).as_integer_ratio() for a in psf.flat]
    base=max(d for _,d in zs)
    k=[n*(base//d) for n,d in zs]
    total=sum(k); absolute=sum(abs(t) for t in k)
    assert len(k)==5041 and sum(a<0 for a in k)==349 and total>0
    return (k,total),{'negative':349,'entries':5041,'raw_denominator':str(base),
        'raw_signed_sum_numerator':str(total),'raw_abs_sum_numerator':str(absolute),
        'normalized_abs_sum':frac(F(absolute,total)),'integer_array_sha256':canonical(k)}
def project(witness,detector,kernel):
    pts,pairs,vals,radii,limits=detector
    w=witness['witness']
    assert w['N']==28 and w['cap']==32 and not w['free']
    direct={pts.index((i,j)):n for i,j,n in w['w']}
    assert len(direct)==len(w['w']) and len(w['w8'])==len(pairs)
    assert set(tuple(pts[i]) for i in direct if i>=588)==set(map(tuple,witness['new_offsets']))
    assert all(type(n)==int for n in [*direct.values(),*w['w8']])
    weights={**direct,**{len(pts)+k:n for k,n in enumerate(w['w8'])}}
    folded=defaultdict(int,direct)
    for n,(a,b) in zip(w['w8'],pairs):
        folded[a]+=n
        folded[b]-=n
    W=sum(direct.values()); L=sum(map(abs,folded.values()))
    assert W==sum(folded.values())<=0
    D=sum(n*vals[t] for t,n in weights.items())/WT
    assert D==sum(n*vals[t] for t,n in folded.items())/WT
    stat=F(sum(abs(n)*radii[t] for t,n in weights.items()),WT*UNIT)
    systematic=sum(abs(n)*limits[t] for t,n in folded.items())/WT
    sky=F(-15*W,1000*WT)
    lower=math.floor(D*UNIT)-math.ceil(stat*UNIT)-math.ceil(systematic*UNIT)-math.ceil(sky*UNIT)-1
    k,total=kernel
    mapping=defaultdict(int)
    for t,n in folded.items():
        if n==0: continue
        i,j=pts[t]
        for z,c in enumerate(k):
            p,q=divmod(z,71)
            mapping[i+35-p,j+35-q]+=n*c
    assert sum(mapping.values())==W*total
    mapping={p:n for p,n in mapping.items() if n}
    report={'new_offsets':witness['new_offsets'],'weights':w['w'],'pair_weights':w['w8'],
        'folded':[[*pts[t],n] for t,n in sorted(folded.items()) if n],'weight_sum':W,'absolute_folded_sum':L,
        'signed_support':len(mapping),'signed_support_sha256':canonical([[*p,str(n)] for p,n in sorted(mapping.items())]),
        'signal':math.floor(D*UNIT),'stat':math.ceil(stat*UNIT),'systematic':math.ceil(systematic*UNIT),
        'sky':math.ceil(sky*UNIT),'reserve':1,'required':lower,'unrounded':{
            'signal':frac(D),'stat':frac(stat),'systematic':frac(systematic),'sky':frac(sky)}}
    return mapping,report

def prepare(root):
    records,images=load(root)
    ref,extended,*proofs=records
    data,noise,mask,psf=images
    det,stats=detector(data,noise,mask,ref,extended)
    k,psfinfo=kernel(psf)
    maps,budgets=zip(*(project(w,det,k) for w in proofs))
    return maps,k[1],{'detector':stats,'kernel':psfinfo,'budgets':budgets}

def foreground(maps,total):
    c=math.cos(1.46573)
    s=math.sin(1.46573)
    def distances(i,j):
        for a,b in itertools.product(range(-2,3),repeat=2):
            y=.06*(i+a/5)+.00760
            x=.06*(j+b/5)+.01460
            u=c*x-s*y
            v=(c*y+s*x)/.46839
            yield u**2+v**2
    def factors(i,j):
        r=list(distances(i,j))
        for m in range(13):
            sigma=.02*300**(m/12)
            yield [math.exp(-.5*t/(sigma*sigma)) for t in r]
    assert abs(sum(next(factors(0,0)))/25-.264532707711)<1e-12
    assert abs(sum(list(factors(1,-1))[3])/25-.421403604907)<1e-12
    sums=[[0]*13 for _ in maps]
    for p in sorted(set().union(*maps)):
        weights=[m.get(p,0) for m in maps]
        for h,values in enumerate(factors(*p)):
            low=sum(math.floor(t*2**60) for t in values)
            high=low+25
            for k,w in enumerate(weights):
                sums[k][h]+=w*(high if w>0 else low)
    return [[ceiling(t*UNIT,WT*total*25*2**60) for t in vector] for vector in sums]
def ceiling(a,b):
    return -((-a)//b)
def box(w):
    b,g=w
    return [1200000-b,1200000+b,-178000-g,-178000+g]
def bind(temp):
    output=Path(temp)/'columns.so'
    subprocess.run(['clang',*FLAGS,str(G/'columns.c'),'-lm','-o',str(output)],check=True)
    lib=ct.CDLL(str(output))
    lib.lens.argtypes=[ct.c_int]*4+[ct.c_void_p,ct.c_void_p]
    lib.lens.restype=None
    lib.test_ray.argtypes=[ct.c_double]*2+[ct.c_void_p]
    lib.test_ray.restype=None
    lib.test_axis.argtypes=[ct.c_void_p]*3
    lib.test_axis.restype=None
    return lib

def test(lib):
    from random import Random
    rng=Random(0xc0ffee)
    tests=0
    for b0,b1 in [(999999,1200000),(-312,332),(-87888,-67000)]:
        for g0,g1 in [(-199999,-170000),(-3333,4444),(1,99999)]:
            native=(ct.c_int*4)(b0,b1,g0,g1)
            for _ in range(32):
                x=(ct.c_double*3)(*(rng.uniform(-7.,7.) for k in range(3)))
                lohi=(ct.c_int64*2)()
                lib.test_axis(x,native,lohi)
                a,b,g=map(F,x)
                for m,t in itertools.product((b0,b1),(g0,g1)):
                    v=(F(27,2)+(a+(b*m+g*t)/10**6)*F(115,6))*6000000*2**30
                    assert lohi[0]<=v<=lohi[1]
                    tests+=1
    samples={}
    for i,j in ((0,0),(-.25,.25),(-13.4921875,26.1015625),(1.1875,-1.4375)):
        p=(ct.c_double*6)()
        lib.test_ray(i,j,p)
        samples[str((i,j))]=[q.hex() for q in p]
    return {'corner_tests':tests,'sample_y_then_x_hex':samples}
def levels(lib,widths,selectors,maps,total,budgets,fg,ns):
    K=len(widths)
    assert K==len(selectors)
    boxes=np.array([box(w) for w in widths],dtype=np.int32)
    out=np.empty((K,784,2),dtype=np.int64)
    supports=sorted(set().union(*maps))
    result=[]
    for n in ns:
        sums=[[0]*784 for _ in range(K)]
        for p in supports:
            lib.lens(*p,n,K,boxes.ctypes.data,out.ctypes.data)
            for k,m in enumerate(selectors):
                w=maps[m].get(p,0)
                if w==0: continue
                a=out[k,:,int(w>0)]
                dst=sums[k]
                for t in a.nonzero()[0]:
                    dst[t]+=w*int(a[t])
        for j,(width,selector) in enumerate(zip(widths,selectors)):
            projections=[ceiling(v*UNIT,WT*total*DEN) for v in sums[j]]+fg[selector]
            largest=max(0,max(projections))
            gap=budgets[selector]['required']-32*largest
            result.append({'budget_index':selector,'width_micro':width,'box_micro':box(width),'axis':n,
                'max_column':largest,'max_indices':[t for t,z in enumerate(projections) if z==largest],
                'gap':gap,'upper':projections,'upper_sha256':canonical(projections)})
            print(n,width,largest,gap,flush=True)
    return result
def main():
    if len(sys.argv)!=3 or not __debug__:
        sys.exit('Use python3 -IB check.py PROJECT_ROOT NEW_OUTPUT_PATH')
    path=Path(sys.argv[2])
    assert not path.exists()
    maps,total,summary=prepare(Path(sys.argv[1]))
    fg=foreground(maps,total)
    print('foreground',fg,flush=True)
    summary.update({
        'scope':'Pre-event research. The conclusion applies to the named finite binary64 samples and the stated detector model.',
        'input_sha256':{str(p):d for p,d in INPUT.items()},
        'source_sha256':{p:digest(G/p) for p in ('check.py','columns.c')},
        'software':{'python':sys.version.split()[0],'numpy':np.__version__,'astropy':astropy.__version__,
            'clang':subprocess.check_output(['clang','--version'],text=True).splitlines()[0],
            'compile_flags':FLAGS},
        'model':{'samples':'Midpoints on a regular square grid. Binary64 coefficients in [constant, b, gamma1] order.',
            'gamma2':.02095511620674982,'centred_grid_side':28,'node_spacing':[6,115],
            'sky_minimum':[-15,1000],'amplitude_cap':32,'signal_denominator':UNIT,
            'detector_weight_denominator':WT,'box_denominator':10**6,'foreground_samples':25},
        'arithmetic':{'coefficient_denominator':2**56,'node_denominator':6000000*2**30,
            'source_mean_denominator':DEN,'foreground_denominator':2**60,
            'convolution':'Use the exact normalized signed kernel. Fold the eight differences before convolution and systematic charges.',
            'projection':'Round each upper bound up once after convolution. The last 13 entries are foreground columns.',
            'gap':'Subtract 32 times the largest nonnegative column upper bound from the required signal after errors, sky and one reserve unit.'}})
    with tempfile.TemporaryDirectory() as temp:
        lib=bind(temp)
        summary['checks']=test(lib)
        summary['results']=levels(lib,WIDTHS,[0,0,1,1],maps,total,summary['budgets'],fg,[2,4,8,16,32,64,128])
    summary['minimum_gap']=[min(row['gap'] for row in summary['results'] if row['width_micro']==w) for w in WIDTHS]
    with path.open('x') as f:
        json.dump(summary,f,separators=(',',':'),sort_keys=True)
        f.write('\n')
    print('sha256',digest(path))
if __name__=='__main__':
    main()
