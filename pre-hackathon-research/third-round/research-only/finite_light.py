"""Pre-event research only. Run with the Starcream root then maximum grid side 32, 64 or 128.
Compile the adjacent C++17 source using clang++ in a temporary directory.
The range checks prove existence in the stated discrete optical model.
The separate numerical diagnostics test historical sources only.
"""
import ctypes as ct, math, subprocess, tempfile, sys, json, hashlib
from fractions import Fraction as F
from pathlib import Path
from astropy.io import fits
import numpy as np
if not __debug__:
    raise ValueError("Enable assertions.")
assert int(sys.argv[2]) in (32,64,128)
ROOT=Path(sys.argv[1]).resolve()
D=ROOT/'pre-hackathon-research'
E=D/'second-round/records'
C=Path(__file__).with_suffix('.cpp')
files=[E/'lensing-joint-refit.json',E/'lensing-extended-aperture.json',E/'lensing-ray-sampling.json',D/'2026-12-11/lensing-research.json']
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
joint,wide,sample,old=[json.loads(t.read_bytes()) for t in files]
assert joint['reference_sha256']==sample['extended_sha256']==sha(files[1])
assert wide['reference_sha256']==sample['reference_sha256']==sha(files[3])
assert wide['parameters']==old['parameters']==[-.029,.08,.128,-.253,.4035608056006097,-.1777856049171243,.02095511620674982,-.0320002439118,-.01593327260276]
with tempfile.TemporaryDirectory() as tmp:
    lib=Path(tmp)/'light.so'
    subprocess.run(['clang++','-std=c++17','-ffp-contract=off','-fno-fast-math','-O3','-fPIC','-shared',str(C),'-o',str(lib)],check=True)
    fn=ct.CDLL(str(lib))
I=ct.c_int64
P=np.ctypeslib.ndpointer(dtype=np.int64,flags="C_CONTIGUOUS")
T=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
fn.render.argtypes=[ct.c_int,I,T,P,P,P,T]
fn.render.restype=None
fn.convolve.argtypes=[P,P,P,P,P,I,P]
fn.convolve.restype=None
def load(name):
    p=ROOT/'datasets/cowls/M25/COSJ100018+022138/F277W'/name
    assert sha(p)==wide['raw_sha256']['F277W/'+name]
    return fits.getdata(p).astype(float)
image=load('data.fits')
kernel=load('psf_71x71.fits')
assert kernel.shape==(71,71) and image.shape==(209,209)
K=list(map(F,kernel.ravel().tolist()))
assert sum(K)>0
total=sum(K)
scaled=[x*(1<<40)/total for x in K]
assert sum(map(abs,scaled))<4*(1<<40)
kl=np.array(list(map(math.floor,scaled)),dtype=np.int64)
kh=np.array(list(map(math.ceil,scaled)),dtype=np.int64)
M=wide['measurements']
pairs=wide['pairs']
offsets=M['offsets']
npx=len(offsets)
assert npx==6680 and len(pairs)==8 and len(set(map(tuple,offsets)))==npx
assert max(i*i+j*j for i,j in offsets)<=2500
centres=np.array([(i+85)*171+j+85 for i,j in offsets],dtype=np.int64)
def add(x,starts=None):
    if starts is None:starts=x
    return x+[x[i]-starts[j] for i,j in pairs]
data=[float(image[104+i,104+j]) for i,j in offsets]
syslim=[.08+.1*max(abs(float(image[104+i+y,104+j+x])-v) for y,x in [(1,0),(-1,0),(0,1),(0,-1)]) for (i,j),v in zip(offsets,data)]
radii=M['radii']
assert len(radii)==npx+8 and min(radii)>0
assert all(l<=10**9*v<=h for l,h,v in zip(M['data_lo'],M['data_hi'],add(list(map(F,data))),strict=True))
Q=2**28
W=10**10
sources=[joint['scene'],wide['fits'][0],old['dense']['results'][4],old['dense']['results'][3],wide['fits'][1],wide['fits'][2]]
amp=np.zeros((6,914),dtype=np.int64)
for m,r in enumerate(sources):
    N=30 if m==0 else r['N']
    assert (r['denominator'] if m==0 else r['x_denominator'])==W
    for k,t in r['x_nonzero']:
        assert 0<=k<=N*N+13
        i,j=divmod(k,N)
        shift=(30-N)//2
        z=(i+shift)*30+j+shift if k<N*N else k-N*N+900
        assert amp[m,z]==0 and (z==913 or t>=0)
        amp[m,z]=t
assert sum(map(int,amp[0,:913]))<=32*W and amp[0,913]==-150000000
sh=sources[0]['systematic_h']
assert len(sh)==npx
stress=max(F(abs(t),10*s) for t,s in zip(sh,M['systematic_floor'],strict=True))
assert stress<1
theta=wide['parameters']
cy,cx,e0,e1,_,_,g2,oy,ox=theta
e=math.hypot(e0,e1)
q=(1-e)/(1+e)
f=math.sqrt(1-q*q)
angle=.5*math.atan2(e0,e1)
constants=np.array([cy,cx,g2,oy,ox,q,f,math.cos(angle),math.sin(angle),2*q/((1+q)*f)])
# Native offsets have no subtraction of the lens-grid origin.
A=math.cos(1.46573)
B=math.sin(1.46573)
glo=np.zeros(171**2,dtype=np.int64)
ghi=glo.copy()
gn=np.zeros((6,171**2))
scale=2**40
weights=[(.02*300**(k/12),int(amp[0,k+900])) for k in range(13)]
for z in range(171**2):
    i=z//171-85
    j=z%171-85
    rs=[]
    for a in range(-2,3):
        for b in range(-2,3):
            y=(i+a/5)*.06+.0076
            x=(j+b/5)*.06+.0146
            rs.append((A*x-B*y)**2+((B*x+A*y)/.46839)**2)
    num=err=0
    for k,(width,w) in enumerate(weights):
        if not np.any(amp[:,900+k]):continue
        vals=[math.exp(-.5*r/(width*width)) for r in rs]
        if w:
            num+=w*sum(math.floor(v*scale) for v in vals)
            err+=25*w
        gn[:,z]+=amp[:,900+k]*(sum(vals)/(25*W))
    den=scale*25*W
    glo[z]=Q*num//den
    ghi[z]=-(-Q*(num+err)//den)
print('Geometry, input intervals and foreground ready.',file=sys.stderr,flush=True)
def ratio(t):
    return {'numerator':t.numerator,'denominator':t.denominator,'upper_ppm':math.ceil(t*10**6)}
out=dict(scope="Pre-event existence proof for the fixed 30 by 30 source, sky and shifts of the joint refit. Use the extended aperture, its 6680 statistical and systematic pixel bounds and eight differences with shared shifts. The optical model uses frozen binary64 affine coefficients and foreground samples. This does not assert continuous optics or statistical calibration.",input_sha256={p.name:sha(p) for p in files+[C,Path(__file__)]},raw_sha256={k:v for k,v in wide['raw_sha256'].items() if k in ('F277W/data.fits','F277W/psf_71x71.fits')},method=[
"Keep the known binary64 affine coefficients, then round each outwards on the 2^-28 grid. Enclose each product at both endpoints of the scale and shear intervals with signed integer arithmetic. Transform to indices with exact factor 115/6 and origin 14.5. Round the resulting end points outwards on the same grid.",
"Bound both tent factors by minimum and maximum absolute distance to each node, including the peak. Sum the nonnegative amplitudes times their products and divide by the number of rays. Enclose the foreground samples on the 2^-40 grid. Use the native unshifted offsets and sample each Gaussian at 5 by 5 positions. Round source and foreground separately to 2^-28.",
"Normalize the full signed kernel using rational arithmetic and bound it on the 2^-40 grid. Convolve the 171 by 171 image by direct signed sums. Round outwards to 2^-28. Reuse parent pixels for differences with opposite endpoints. Add the exact sky and shifts before testing against outward measurement bounds. The numerator for the statistical test is in units of 1/(10^10 times 2^28).",
"The five diagnostic scene estimates are separate binary64 calculations at the specified points only. Rebuild the kernel sum directly. For differences, compute shortest paths on their small graph with one fixed zero node and test all ordered endpoints. Single pixels outside this graph connect only to zero. Published measurement radii and offsets are treated as inputs."],amplitude_numerator=int(amp[0,:913].sum()),amplitude_denominator=W,systematic=ratio(stress),bounds=[],diagnostics=[])
def diag(m,n,vals):
    r=sources[m]
    ref=sample['scenes'][m-1]
    size=ref['n_pixels']
    radii0=np.asarray(radii[:size]+radii[-8:])/1e9
    s=np.asarray(syslim[:size])
    residual=np.asarray(data[:size])-vals[:size]-amp[m,913]/W
    shifts=np.asarray(r['systematic_h'])/W if 'systematic_h' in r else np.asarray(r['h'])/1e9
    fixed=abs(np.asarray(add((residual-shifts).tolist())))/radii0
    peak=float(np.max((abs(residual)-s)/radii0[:size]))
    important=sorted({p for edge in pairs for p in edge})
    # Eliminate the remaining pixels. They meet the graph only at the fixed zero.
    dim=len(important)+1
    dist=np.full((dim,dim),math.inf)
    np.fill_diagonal(dist,0.)
    dist[:-1,-1]=dist[-1,:-1]=radii0[important]
    for k,(a,b) in enumerate(pairs):
        i,j=important.index(a),important.index(b)
        dist[i,j]=dist[j,i]=radii0[size+k]
    for i in range(dim):
        dist=np.minimum(dist,dist[i,None,:]+dist[:,i,None])
    np.fill_diagonal(dist,math.inf)
    low=np.append((residual-s)[important],0.)
    high=np.append((residual+s)[important],0.)
    peak=max(peak,float(np.max((low[:,None]-high[None,:])/dist)))
    case=next(c for c in ref['cases'] if c['rays_per_pixel']==n*n)
    delta=max(abs(case['reoptimized_peak']-peak),abs(case['fixed_peak']-float(max(fixed))))
    assert delta<1e-8,(m,n,max(fixed),peak,case)
    assert np.flatnonzero(fixed>1).tolist()==case['fixed_failing_rows']
    return dict(name=ref['name'],rays=n*n,fixed_peak=float(max(fixed)),optimized=peak,max_difference=delta)
def evaluate(n,rad):
    lo=np.zeros(171**2,dtype=np.int64)
    hi=lo.copy()
    nom=np.zeros((6,171**2))
    fn.render(n,rad,constants,amp,lo,hi,nom)
    lo+=glo
    hi+=ghi
    buf=np.zeros((2,npx),dtype=np.int64)
    fn.convolve(lo,hi,kl,kh,centres,npx,buf)
    lower=buf[0].tolist()
    upper=buf[1].tolist()
    sky=int(amp[0,913])
    used=[]
    slack=[]
    for l,h,d1,d2,t,allow in zip(add(lower,upper),add(upper,lower),M['data_lo'],M['data_hi'],add([s+sky for s in sh]),radii,strict=True):
        worst=max(h*W+Q*(t-10*d1),Q*(10*d2-t)-l*W)
        used.append(F(worst,10*Q*allow))
        slack.append(10*Q*allow-worst)
    p=max(used)
    print(n,rad,float(p),min(slack)/(Q*W),file=sys.stderr,flush=True)
    assert p<=1
    out['bounds'].append(dict(rays=n*n,max_statistical=ratio(p),row=used.index(p),minimum_statistical_slack_numerator=min(slack),slack_denominator=Q*W,integer_bounds_sha256=hashlib.sha256(buf.astype('<i8').tobytes()).hexdigest()))
    offset=np.asarray(offsets)
    for m in range(1 if n>=32 else 6):
        windows=np.lib.stride_tricks.sliding_window_view((gn[m]+nom[m]).reshape(171,171),(71,71))
        pred=np.einsum('abcd,cd->ab',windows,kernel[::-1,::-1]/float(total),optimize=False)
        vals=pred[offset[:,0]+50,offset[:,1]+50]
        if m:
            out['diagnostics'].append(diag(m,n,vals))
        else:
            assert all(l<=v*Q<=h for l,h,v in zip(lower,upper,vals,strict=True))
            vals+=np.asarray(sh)/W+sky/W
            peak=max(abs(np.asarray(add((np.asarray(data)-vals).tolist())))/(np.asarray(radii)*1e-9))
            if n<=32:
                ref=next(row for row in joint['checks'] if row['rays_per_pixel']==n**2)
                assert abs(peak-ref['statistical_max'])<1e-9
            out['bounds'][-1]['centre_numerical_peak']=float(peak)
radius=40
out['box_micro']=[1200000-radius,1200000+radius,-178000-radius,-178000+radius]
for n in (2,4,8,16,32,64,128):
    if n<=int(sys.argv[2]):evaluate(n,radius)
print(json.dumps(out,indent=2))
