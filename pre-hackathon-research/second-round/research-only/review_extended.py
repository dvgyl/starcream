"""Independent pre-event lens review. Supply the project root and optionally an output path.
The detector and 35-bit ray conventions adapt the earlier independent F277W review.
Use exact integer arithmetic for each bound after the specified binary64 samples.
"""
from pathlib import Path
import json, sys, hashlib, statistics, math, itertools
from fractions import Fraction as F
from astropy.io import fits
import numpy as np
if not __debug__: raise RuntimeError('Run with Python assertions enabled.')
R=Path(sys.argv[1]).resolve()
J=R/'pre-hackathon-research/2026-12-11/lensing-research.json'
info=json.loads(J.read_bytes())
sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest()
tiny=10**9; W=10**10
JJ=R/'pre-hackathon-research/second-round/records/lensing-extended-aperture.json'
record=json.loads(JJ.read_bytes())
assert sha(J)==record['reference_sha256']
assert sha(J.with_name('lensing-cap-stress.json'))==record['cap_reference_sha256']
assert record['parameters']==info['parameters']
assert record['raw_sha256']==info['raw_sha256']
rr=record['measurements']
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
assert len(st)==676 and len(pts)==588
assert edges==[tuple(e) for e in record['pairs']]
pts+=xy(valid&(r2>196)&(r2<=2500))+xy(valid&(r2<9))
assert pts==rr['offsets'] and len(pts)==6680 and len(set(map(tuple,pts)))==6680
assert all(196 < i*i+j*j <= 2500 for i,j in pts[588:6655])
assert all(i*i+j*j < 9 for i,j in pts[6655:])
ps=[(i+mid,j+mid) for i,j in pts]
Y=augment([F(float(img[p])) for p in ps])
E=[F(float(err[p]))**2 for p in ps]
S=[F(2,25)+max(abs(F(float(img[i+di,j+dj]))-F(float(img[i,j]))) for di,dj in [(1,0),(-1,0),(0,1),(0,-1)])/10 for i,j in ps]
A=[scale((v+vp)*(435*tiny//100)**2) for v in E]+[scale((vd+E[i]+E[j])*(33*tiny//10)**2) for i,j in edges]
small=lambda a:a[:140]+a[-8:]
assert A==rr['radii'] and small(A)==info['radii']
assert [math.floor(v*tiny) for v in Y]==rr['data_lo'] and [math.ceil(v*tiny) for v in Y]==rr['data_hi']
assert [math.floor(v*tiny) for v in S]==rr['systematic_floor']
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
grid=list(itertools.product(range(-85,86),repeat=2))
rays=[[ray(i+a,j+b) for a,b in itertools.product([-.25,.25],repeat=2)] for i,j in grid]
light=[list(lenslight(i,j)) for i,j in grid]
print("Built independent rays.",flush=True)
def trim(N):
 h=(30-N)//2
 return [30*(i+h)+j+h for i in range(N) for j in range(N)]+list(range(900,913))
H = 2**35
G = 2**38
def hats2(c,a,t,b0,b1,g0,g1):
 r=115*c*H+87*B*H
 d=6*B
 s=115*a*H
 u=115*t*H
 
 # Floor the sum only once. Shear is negative.
 left=r//d+(min((s//d)*b0,(s//d)*b1)+min(-((-u)//d)*g0,-((-u)//d)*g1))//10**6
 right=-((-r)//d)-((min(((-s)//d)*b0,((-s)//d)*b1)+min(-(u//d)*g0,-(u//d)*g1))//10**6)
 for j in range(max(0,left//H),min(30,right//H+2)):
  lo=max(0,H-max(abs(j*H-left),abs(j*H-right)))
  hi=max(0,H-max(j*H-right,left-j*H,0))
  if hi:yield j,lo,hi

def pixel_bounds(idx,box):
 row={}
 for u,v in rays[idx]:
  for i,L,U in hats2(*u,*box):
   for j,X,Z in hats2(*v,*box):
    k=30*i+j
    l,h=row.get(k,(0,0))
    row[k]=(l+L*X,h+U*Z)
 d=4*H*H//G
 for k,(l,h) in row.items():yield k,l//d,-((-h)//d)
 d=T//G
 for k,l,h in light[idx]:yield 900+k,l//d,-((-h)//d)

def dual(rec):
 N=rec['N']
 assert N==28 and rec['cap']==32 and rec['free']==False
 box=rec['box_micro']
 psi={tuple(pt):i for i,pt in enumerate(pts)}
 direct={psi[y,x]:v for y,x,v in rec['w']}
 assert len(direct)==len(rec['w']) and len(rec['w8'])==len(edges)
 w=[direct.get(i,0) for i in range(len(pts))]+rec['w8']
 z=w[:len(pts)]
 for (i,j),v in zip(edges,rec['w8']):z[i]+=v;z[j]-=v
 sw=sum(z)
 assert sw==rec['w_sum']<=0
 signal=math.floor(sum(v*d for v,d in zip(w,Y))*tiny/W)
 stat=math.ceil(F(sum(abs(v)*a for v,a in zip(w,A)),W))
 syst=math.ceil(sum(abs(v)*s for v,s in zip(z,S))*tiny/W)
 skycost=math.ceil(F(-sw*15000000,W))
 assert [signal,stat,syst,skycost]==[rec[t] for t in ['signal','stat','systematic','sky']]
 projected=[0]*len(grid)
 for i,v in enumerate(z):
  if not v:continue
  y,x=pts[i]
  idx=(85+y)*171+85+x
  for di,dj,wk in pairlist: projected[idx+171*di+dj]+=v*wk
 assert sum(projected)==sw*KS
 outs=[0]*913
 for idx,v in enumerate(projected):
  if v:
   for k,l,h in pixel_bounds(idx,box):outs[k]+=v*(l if v<0 else h)
 upper=[math.ceil(F(outs[k]*tiny,W*KS*G)) for k in trim(N)]
 assert upper==rec['projection_upper'] and max(upper)==rec['max_column']
 margin=signal-stat-syst-skycost-max(0,max(upper))*32-1
 assert margin==rec['margin']>0
 ext={tuple(pts[t]) for t in direct if t>=588}
 counts=dict(original=sum(t<588 for t in direct),inner=sum(t>=6655 for t in direct),outer=sum(588<=t<6655 for t in direct),difference=sum(v!=0 for v in rec['w8']))
 assert counts==rec['nonzero_counts']
 print('verified',box,margin,counts,flush=True)
 return dict(rectangle_micro=box,margin_1e9=margin,column_count=len(upper),counts=counts),ext

assert record['main_box']==[1199750,1200250,-178500,-177500]
boxes={tuple(r['box_micro']) for r in record['exclusions'][1:]}
assert boxes=={(b,b+250,g,g+500) for b in (1199750,1200000) for g in (-178500,-178000)}
duals,subsets=zip(*(dual(r) for r in record['exclusions']))
assert len(duals)==5 and len(subsets[1])==11 and all(e==subsets[1] for e in subsets[2:])

def scene(r):
 N=r['N']
 box=r['box_micro']
 assert box=={30:record['main_box'],24:[403560,403560,-177800,-177800],28:[1200000,1200000,-178000,-178000]}[N]
 assert r['x_denominator']==W and r['sky_free']==(N==28)
 coeffs=[0]*(N*N+14)
 for i,c in r['x_nonzero']:
  assert type(i)==int and 0<=i<len(coeffs) and type(c)==int and c!=0 and coeffs[i]==0
  coeffs[i]=c
 sky0=coeffs.pop()
 assert min(coeffs)>=0 and sum(coeffs)==r['amplitude_sum_numerator']<=32*W
 assert r['sky_free'] or sky0>=-150000000
 x=dict(zip(trim(N),coeffs))
 P=1<<20; K=1<<36
 lo=[];hi=[]
 for idx in range(len(grid)):
  a=b=0
  for k,l,h in pixel_bounds(idx,box):
   if x.get(k,0):
    a+=x[k]*l
    b+=x[k]*h
  lo.append(a*P//(W*G))
  hi.append(-((-b*P)//(W*G)))
 assert all(0<=l<=h for l,h in zip(lo,hi))
 L=np.array(lo,dtype=np.int64).reshape(171,171)
 U=np.array(hi,dtype=np.int64).reshape(171,171)
 # Add each shifted image separately. Sum only after selecting the adverse sign.
 low=np.zeros((101,101),dtype=np.int64)
 high=low.copy()
 bound=0;peak=max(hi)
 for di,dj,w in pairlist:
  down=w*K//KS
  up=-((-w*K)//KS)
  bound+=max(abs(up),abs(down))
  assert bound*peak<2**63
  a=35+di;b=35+dj
  low+=down*(L if down>=0 else U)[a:a+101,b:b+101]
  high+=up*(U if up>=0 else L)[a:a+101,b:b+101]
 def endpoint(m,sgn):
  return [sgn*(sgn*(int(m[50+i,50+j])*W+sky0*P*K)*tiny//(W*P*K)) for i,j in pts]
 l=endpoint(low,1);u=endpoint(high,-1)
 l0=l.copy();u0=u.copy()
 l.extend(l0[i]-u0[j] for i,j in edges)
 u.extend(u0[i]-l0[j] for i,j in edges)
 assert l==r['lo'] and u==r['hi']
 h=r['h'];assert len(h)==len(S)
 assert all(isinstance(a,int) for a in h)
 q=F(*r['limit'])
 assert 0<q<=1
 rates=[max(F(aa+hh)-datum*tiny,datum*tiny-(bb+hh))/a for aa,bb,hh,datum,a in zip(u,l,augment(h),Y,A)]
 sy=[abs(F(v,tiny))/s for v,s in zip(h,S)]
 assert max(rates)<=q and max(sy)<=q
 assert math.ceil(max(rates)*10**6)==r['largest_statistical_ratio_ceil_ppm']
 assert math.ceil(max(sy)*10**6)==r['largest_systematic_ratio_ceil_ppm']
 slack=[rad-max(bb+hh-ll,uu-aa-hh) for bb,aa,hh,uu,ll,rad in zip(u,l,augment(h),rr['data_hi'],rr['data_lo'],A)]
 syextra=[b-abs(a) for a,b in zip(h,rr['systematic_floor'])]
 assert min(slack)>=0 and min(syextra)>=0
 result=dict(N=N,box_micro=box,coefficient_sum_numerator=sum(coeffs),sky_numerator=sky0,sky_free=r['sky_free'],x_denominator=W,rows=len(rates),endpoint_matches=2*len(rates),max_stat_ratio=float(max(rates)),max_systematic_ratio=float(max(sy)),min_nominal_stat_slack_1e9=min(slack),min_nominal_systematic_slack_1e9=min(syextra))
 print('verified fit',result,flush=True)
 return result

scenes=[scene(r) for r in record['fits']]
result=dict(reference_sha256=sha(JJ),review='Independent pre-event arithmetic replay by a second AI agent. It uses the earlier independent F277W detector and ray conventions. It is not an external peer review.',scope='The 11 extra rows exclude 28 nodes per axis over the closed rectangle only with the declared cap, floor, finite source basis, original noise model and lens geometry. The near-catalogue example and 28-node free-sky example are points. No claim of observational coverage, identification of the true source, or minimum number of new rows.',method='Rebuild the F277W detector from four raw FITS inputs. Check the pixel selection, 676 sky stamps, observation intervals and all radii. Calculate signed projections with unbounded integers. Check every weighted model column. Rebuild the fitting scenes by integer sums of shifted model images. Verify every stored endpoint, exact data residual and shift. Check nominal tolerances again at adverse rounded endpoints.',raw_files=4,blank_stamps=len(st),pixels=len(pts),differences=len(edges),additional_coordinates=sorted(subsets[1]),exclusions=duals,fits=scenes)
if len(sys.argv)>2: Path(sys.argv[2]).write_text(json.dumps(result,indent=2)+'\n')
print('All extended lens checks passed.')
