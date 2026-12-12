"""Replay pre-event extended-aperture research with Python, NumPy, SciPy and Astropy.

Run with the Starcream research root and the JSON evidence path as the two arguments.
The replay reads the original open F277W measurements and the earlier research records.
No hidden filter is used. The derived masks are exploratory.
"""
import sys
if not __debug__:
 raise RuntimeError("Run without Python optimisation. The replay uses assertions.")
if len(sys.argv)!=3:
 raise SystemExit("Supply the Starcream research root and the evidence file path.")
from pathlib import Path
import json, os, hashlib, statistics, math, itertools
from fractions import Fraction as F
from astropy.io import fits
import numpy as np
R=Path(sys.argv[1])
J=R/'pre-hackathon-research/2026-12-11/lensing-research.json'
info=json.loads(J.read_bytes())
sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest()
tiny=10**9; W=10**10
def load(name):
 f='F277W/'+name+'.fits'
 fpath=R/'datasets/cowls/M25/COSJ100018+022138'/f
 assert sha(fpath)==info['raw_sha256'][f]
 return fits.getdata(fpath).astype(float)
img,err,mask,kern=map(load,['data','noise_map','mask_extra_galaxies','psf_71x71'])
n=len(img)
mid=n//2
valid=(mask==0)&np.isfinite(img)&np.isfinite(err)&(img!=-99)&(err>0)
y0,x0=np.mgrid[-mid:mid+1,-mid:mid+1]
r2=y0*y0+x0*x0
# Original clocked annulus, then the complement inside that same annulus.
ring=valid&(r2<=196)&(r2>=9)
thin=ring&(y0%2==0)&(x0%2==0)
xy=lambda z:[list(map(int,v)) for v in np.column_stack([y0[z],x0[z]])]
pts=xy(thin)+xy(ring&~thin)
assert pts==info['dense']['offsets'] and pts[:140]==info['geometry']['offset_yx']
edges=[(pts.index([i,j]),pts.index([i,j+2])) for i,j in ((-6,-2),(-6,0),(-2,-6),(0,-6),(2,4),(0,6),(6,-2),(6,0))]
assert [list(z) for z in edges]==info['geometry']['pairs']
sky=valid&(r2>350**2/6**2)
med=np.median(img[sky]); width=2*1.4826*np.median(abs(img[sky]-med))
st=[]
for i,j in itertools.product(range(4,n-4,6),repeat=2):
 if not sky[i-3:i+4,j-3:j+4].all():continue
 sq=img[i-3:i+4,j-3:j+4]
 if abs((sq.sum()-sq[1:-1,1:-1].sum())/24-med)<=width:
  st.append(list(map(F,sq[1:-1,1:-1].ravel().tolist())))
print(len(st),'blank patches')
vp=max(map(statistics.variance,zip(*st)))
vd=statistics.variance([a[11]-a[13] for a in st])
def scale(v):return math.isqrt(math.ceil(v)-1)+1
def augment(x):return x+[x[i]-x[j] for i,j in edges]
ps=[(i+mid,j+mid) for i,j in pts]
Y=augment([F(float(img[p])) for p in ps])
E=[F(float(err[p]))**2 for p in ps]
S=[F(2,25)+max(abs(F(float(img[i+di,j+dj]))-F(float(img[i,j]))) for di,dj in [(1,0),(-1,0),(0,1),(0,-1)])/10 for i,j in ps]
A=[scale((v+vp)*(435*tiny//100)**2) for v in E]+[scale((vd+E[i]+E[j])*(33*tiny//10)**2) for i,j in edges]
small=lambda a:a[:140]+a[-8:]
assert A==info['dense']['radii'] and small(A)==info['radii']
assert [math.floor(v*tiny) for v in Y]==info['dense']['d_lo'] and [math.ceil(v*tiny) for v in Y]==info['dense']['d_hi']
assert [math.floor(v*tiny) for v in S]==info['dense']['sys_floor']
print('all pixel selections, data, radii and systematics matched')
# Exact denominators for the fixed binary64 constants. Higher precision than the producer.
B=1<<110
Q=6*B*10**6
T=4*Q*Q*25
def fixed(x):
 a,b=x.as_integer_ratio()
 assert B%b==0
 return a*(B//b)
kernel=[fixed(v) for v in kern.ravel().tolist()]
KS=sum(kernel); assert KS>0 and sum(v<0 for v in kernel)==349
pairlist=[(35-i,35-j,kernel[71*i+j]) for i in range(71) for j in range(71) if kernel[71*i+j]]
cy,cx,e0,e1,bc,gc,g2,oy,ox=info['parameters']
q=(1-math.hypot(e0,e1))/(1+math.hypot(e0,e1));f=math.sqrt(1-q*q)
ph=math.atan2(e0,e1)/2;norm=2*q/((1+q)*f)
C=math.cos(ph);D=math.sin(ph)
def array_ray(i,j):
 x=j*.06-ox;y=i*.06-oy
 a=x-cx;b=y-cy
 r=C*a+D*b;t=C*b-D*a
 den=np.sqrt(q*q*r*r+t*t+1e-8)
 ax=norm*np.arctan(f*r/den)
 ay=norm*np.arctanh(f*t/den)
 return [(y-g2*a,-C*ay-D*ax,b),(x-g2*b,-C*ax+D*ay,-a)]
def mapray(i,j,b=1.2,g=-.178): return [a+b*h+g*t for a,h,t in array_ray(i,j)]
YI,XI=mapray(y0,x0); Rsource=np.hypot(YI,XI)
syst=.08+np.max(abs(img-np.stack([np.roll(img,d,axis=ax) for d in [-1,1] for ax in (0,1)])),axis=0)/10
rd=np.hypot(x0,y0)
noise=np.ceil(np.sqrt(float(vp)+err**2)*4.35*1e9)/1e9

from scipy.signal import fftconvolve
def foreground(i,j,variant=(-.0076,-.0146,.46839,-1.46573)):
 cy,cx,ratio,ang=variant
 h,k=math.cos(ang),math.sin(ang)
 r=[]
 for a,b in itertools.product(range(-2,3),repeat=2):
  y=(i+a/5)*.06-cy;x=(j+b/5)*.06-cx
  r.append((h*x+k*y)**2+((h*y-k*x)/ratio)**2)
 return np.stack([np.exp(-.5*np.array(r)/(.02*300**(idx/12))**2).mean(axis=0) for idx in range(13)])
def model(r,b,g,fg,i=y0,j=x0):
 x=np.zeros(r['N']**2+14)
 for idx,v in r['x_nonzero']:x[idx]=v/r['x_denominator']
 N=r['N']
 m=sum(f*q for f,q in zip(fg,x[-14:-1]))
 from scipy.ndimage import map_coordinates
 for a,c in itertools.product([-.25,.25],repeat=2):
  y,p=mapray(i+a,j+c,b,g)
  y=y*115/6+(N-1)/2;p=p*115/6+(N-1)/2
  m+=.25*map_coordinates(x[:N*N].reshape(N,N),[y,p],order=1,mode='grid-constant')
 return fftconvolve(m,kern/kern.sum(),mode='same')+x[-1]
def physical(pts):
 return [list(map(int,o)) for o in pts]


import functools
def ray(i,j):
 x=j*.06-ox;y=i*.06-oy
 a=x-cx;b=y-cy
 r=C*a+D*b;t=C*b-D*a
 den=math.sqrt(q*q*r*r+t*t+1e-8)
 ax=norm*math.atan(f*r/den)
 ay=norm*math.atanh(f*t/den)
 return [(fixed(y-g2*a),fixed(-C*ay-D*ax),fixed(b)),(fixed(x-g2*b),fixed(-C*ax+D*ay),fixed(-a))]
def lenslight(i,j):
 # Enclose each binary64 sample to 52 fractional bits.
 h=math.cos(-1.46573);k=math.sin(-1.46573)
 r=[]
 for a,b in itertools.product(range(-2,3),repeat=2):
  y=(i+a/5)*.06+.0076;x=(j+b/5)*.06+.0146
  r.append((h*x+k*y)**2+((h*y-k*x)/.46839)**2)
 for z in range(13):
  s=.02*300**(z/12)
  t=sum(math.floor(math.ldexp(math.exp(-.5*v/(s*s)),52)) for v in r)
  u=T//(25*2**52)
  yield z,t*u,(t+25)*u
G=2**38;H=2**35
def obs(i,j):
 a=i+mid;b=j+mid
 assert valid[a,b] and i*i+j*j<=2500
 d=F(float(img[a,b]));r=scale((F(float(err[a,b]))**2+vp)*(435*tiny//100)**2)
 s=F(2,25)+max(abs(F(float(img[a+y,b+x]))-d) for y,x in [(0,1),(0,-1),(1,0),(-1,0)])/10
 return d,r,s
def hats(c,a,t,b0,b1,g0,g1,N):
 den=6*B
 v=(115*c+3*(N-1)*B)*H
 h=115*a*H;u=115*t*H
 l=v//den+(min((h//den)*b0,(h//den)*b1)+min(-((-u)//den)*g0,-((-u)//den)*g1))//10**6
 r=-((-v)//den)-((min(((-h)//den)*b0,((-h)//den)*b1)+min(-(u//den)*g0,-(u//den)*g1))//10**6)
 for p in range(max(0,l//H),min(N,r//H+2)):
  low=max(0,H-max(abs(p*H-l),abs(p*H-r)))
  high=max(0,H-max(p*H-r,l-p*H,0))
  if high:yield p,low,high
@functools.lru_cache(None)
def bg(i,j):
 return [(idx,lo//(T//G),-((-hi)//(T//G))) for idx,lo,hi in lenslight(i,j)]
@functools.lru_cache(None)
def rlist(i,j,nq):
 return [ray(i+(a+.5)/nq-.5,j+(b+.5)/nq-.5) for a,b in itertools.product(range(nq),repeat=2)]
def basis(i,j,box,N,nq=2):
 row={}
 for u,v in rlist(i,j,nq):
  for y,l,h in hats(*u,*box,N):
   for x,L,U in hats(*v,*box,N):
    k=y*N+x
    lo,hi=row.get(k,(0,0))
    row[k]=(lo+L*l,hi+U*h)
 d=nq**2*H*H//G
 for k,(lo,hi) in row.items():yield k,lo//d,-((-hi)//d)
 for k,l,h in bg(i,j):yield N*N+k,l,h
def exact(r,box,show=True):
 wt={(y,x):a for y,x,a in r['w']};N=r['N'];w8=r['w8']
 c=sum(wt.values())
 assert c<=0 and (not r['free'] or c==0)
 for a,(i,j) in zip(w8,edges):
  if a:
   for k,t in [(i,a),(j,-a)]:
    y,x=pts[k];wt[y,x]=wt.get((y,x),0)+t
 val=F(0);statv=sum(abs(a)*v for a,v in zip(w8,A[-8:]));sy=F(0)
 for i,j,w in r['w']:statv+=abs(w)*obs(i,j)[1]
 proj={}
 for (y,x),w in wt.items():
  d,rad,ss=obs(y,x)
  val+=w*d;sy+=abs(w)*ss
  for i,j,k in pairlist:proj[i+y,j+x]=proj.get((i+y,j+x),0)+k*w
 out=[0]*(N*N+13)
 for (i,j),u in proj.items():
  if u:
   for k,l,h in basis(i,j,box,N):out[k]+=u*(l if u<0 else h)
 U=[math.ceil(F(x*tiny,KS*W*G)) for x in out]
 signal=math.floor(val*tiny/W);st=math.ceil(F(statv,W));system=math.ceil(sy*tiny/W);sky=math.ceil(F(-c*15000000,W))
 gap=signal-st-system-sky-r['cap']*max(0,max(U))-1
 print('verified',N,box,r['free'],'margin',gap,'maxcol',max(U),'actual',signal,'stat',st,'systematic',system,'sky',sky,flush=True)
 return r | dict(box_micro=box,w_sum=c,signal=signal,stat=st,systematic=system,sky=sky,max_column=max(U),projection_upper=U,margin=gap)


import scipy.sparse as sp
def makebasis(N,box):
 ii=[];jj=[];ll=[];hh=[]
 for i in range(-85,86):
  for j in range(-85,86):
   p=171*(i+85)+(j+85)
   for k,l,h in basis(i,j,box,N):
    ii.append(p);jj.append(k);ll.append(l);hh.append(h)
 print('computed',N,box,flush=True)
 return [sp.csr_matrix((v,(ii,jj)),shape=(171**2,N*N+13),dtype=np.int64) for v in (ll,hh)]


import scipy.sparse as sp
from scipy.signal import convolve2d
def trim(N):
 d=(30-N)//2
 return [(i+d)*30+(j+d) for i in range(N) for j in range(N)]+list(range(900,913))
obspts=pts+xy(valid&(rd>14)&(rd<=50))+xy(valid&(rd<3))
assert len(obspts)==6680
K=2**36;P=2**20
klo=np.array([v*K//KS for v in kernel],dtype=np.int64).reshape(71,71)
khi=np.array([-((-v*K)//KS) for v in kernel],dtype=np.int64).reshape(71,71)
def pre(mat,x,high):
 # Exact sum before fixed rounding, via two base-2^18 digits of x and a small high carry.
 dig=2**18
 lo=(mat@(x%dig)).astype(object)
 hi=(mat@(x//dig)).astype(object)
 assert int(x.max())<2**39 and int(np.diff(mat.indptr).max())<=32
 assert int(x.max()//dig)*G*32<2**63
 vals=hi*dig+lo
 div=G*W//P
 return (-((-vals)//div) if high else vals//div).astype(np.int64).reshape(171,171)
def fast(a,b):
 return convolve2d(a,b,mode='valid')
def predict(r):
 N=r['N'];x=np.zeros(914,dtype=np.int64)
 q=np.array(trim(N)+[913]);assert r['x_denominator']==W
 for idx,c in r['x_nonzero']:x[q[idx]]=c
 assert min(x[:-1])>=0
 assert sum(x[:-1])<=32*W
 l,h=[pre(a,x[:-1],s==1) for s,a in enumerate(makebasis(30,r['box_micro']))]
 assert np.all(h>=l) and int(h.max())*int(np.maximum(abs(klo),abs(khi)).sum())<2**63
 lo=fast(l,np.maximum(klo,0))+fast(h,np.minimum(klo,0))
 hi=fast(h,np.maximum(khi,0))+fast(l,np.minimum(khi,0))
 assert np.all(lo<=hi)
 def enc(inp,sg):
  v=[sg*((sg*(int(inp[a+50,b+50])*W+int(x[-1])*P*K)*tiny)//(P*K*W)) for a,b in obspts]
  return v
 return enc(lo,1),enc(hi,-1)
ds=[obs(*p) for p in obspts]

def run_replay():
 evidence=json.loads(Path(sys.argv[2]).read_bytes())
 assert evidence['reference_sha256']==sha(J)
 assert evidence['cap_reference_sha256']==sha(J.parent/'lensing-cap-stress.json')
 assert evidence['raw_sha256']==info['raw_sha256']
 assert evidence['parameters']==info['parameters']
 assert evidence['pairs']==[list(pair) for pair in edges]
 dd=augment([a for a,b,c in ds])
 rad=[b for a,b,c in ds]+A[-8:]
 assert evidence['measurements']==dict(offsets=obspts,data_lo=[math.floor(v*tiny) for v in dd],data_hi=[math.ceil(v*tiny) for v in dd],radii=rad,systematic_floor=[math.floor(c*tiny) for a,b,c in ds])
 center=[1200000,1200000,-178000,-178000]
 box=[1199750,1200250,-178500,-177500]
 assert evidence['main_box']==box
 cap=json.loads((J.parent/'lensing-cap-stress.json').read_bytes())
 prev=[info['dense']['results'][idx] for idx in (4,3,0)]+[cap['point_fits'][1]]
 fg=foreground(y0,x0)
 for scene,row in zip(prev,evidence['extrapolation'],strict=True):
  lo,hi,l,h=scene['box_micro']
  b=(lo+hi)/2e6;g=(l+h)/2e6
  pred=model(scene,b,g,fg)
  test=valid&(rd>14)&(rd<=50)
  ratio=abs(pred-img)/(syst+noise)
  assert row['total']==int(test.sum()) and row['N']==scene['N']
  assert row['fail_count']==int((test&(ratio>1)).sum())
  assert abs(float(ratio[test].max())-row['worst_ratio'])<1e-8
 print("The exterior predictions and error counts agree.",flush=True)
 size=len(evidence['exclusions'])
 assert size in (5,21)
 boxes=[center]
 for m in ([2] if size==5 else [2,4]):
  for i,j in itertools.product(range(m),repeat=2):
   boxes.append([1199750+500*i//m,1199750+500*(i+1)//m,-178500+1000*j//m,-178500+1000*(j+1)//m])
 for v,region in zip(evidence['exclusions'],boxes,strict=True):
  assert v['N']==28 and v['box_micro']==region and v['cap']==32 and not v['free']
  assert len(v['w8'])==8 and len(set((i,j) for i,j,w in v['w']))==len(v['w'])
  assert all((i,j) in set(map(tuple,obspts)) for i,j,w in v['w'])
  out=exact(v,region)
  assert out==v and out['margin']>0 and out['w_sum']<=0
  assert v['nonzero_counts']==dict(original=sum(9<=i*i+j*j<=196 for i,j,w in v['w']),outer=sum(i*i+j*j>196 for i,j,w in v['w']),inner=sum(i*i+j*j<9 for i,j,w in v['w']),difference=sum(w!=0 for w in v['w8']))
 for v,(N,region,free) in zip(evidence['fits'],[(30,box,False),(24,[403560,403560,-177800,-177800],False),(28,center,True)],strict=True):
  assert v['N']==N and v['box_micro']==region and v['sky_free']==free
  coeffs=dict(v['x_nonzero'])
  assert len(coeffs)==len(v['x_nonzero']) and v['x_denominator']==W
  sky=coeffs.pop(N*N+13)
  assert free or sky>=-150000000
  assert all(0<=i<N*N+13 and x>=0 for i,x in coeffs.items())
  assert v['amplitude_sum_numerator']==sum(coeffs.values())<=32*W
  lo,hi=predict(v)
  lo0,hi0=lo.copy(),hi.copy()
  lo+=[lo0[i]-hi0[j] for i,j in edges]
  hi+=[hi0[i]-lo0[j] for i,j in edges]
  assert lo==v['lo'] and hi==v['hi'] and len(v['h'])==6680
  shift=augment(v['h'])
  stat=max(max((u+t)-d*tiny,d*tiny-(l+t))/r for u,l,t,d,r in zip(hi,lo,shift,dd,rad,strict=True))
  sy=max(F(abs(h),tiny)/s for h,(_,r,s) in zip(v['h'],ds,strict=True))
  assert max(stat,sy)<=F(*v['limit'])<=1
  assert math.ceil(stat*10**6)==v['largest_statistical_ratio_ceil_ppm']
  assert math.ceil(sy*10**6)==v['largest_systematic_ratio_ceil_ppm']
  print("Passed",N,region,len(dd),"measurements.",flush=True)
 print("Extended aperture replay passed.")
if __name__=='__main__':
 run_replay()
