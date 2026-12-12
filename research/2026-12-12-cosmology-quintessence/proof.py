from model import *
from flint import ctx,arb as A,arb_mat
from functools import lru_cache
import math
ctx.prec=128
def a(x):
 if isinstance(x,A):return x
 if isinstance(x,(float,np.floating,np.ndarray)):return A(str(x))
 return A(x)
def down(x,n=12):return int((x*10**n).lower().floor().unique_fmpz())
def up(x,n=12):return -down(-x,n)
def rat(v,n=12):return A(int(v))/10**n
def dec(x,n=12):return rat(down(x,n),n)
def fmt(x):return float(x.mid()) if isinstance(x,A) else x
def amx(*args):return max(x.upper() for x in args)
def amin(*args):return min(x.lower() for x in args)
def exactf(x):
 p,q=float(x).as_integer_ratio()
 return A(p)/q
m0=a('.06'); rad0=a(rad);nu0=a(nu)
ka=list(map(a,k));wa=list(map(a,w))
y0=a('3.33');zero=A(0);one=A(1);vfix=a('.15936')
def lo(y):return y**3*(1+a('.000235')*y)
# The integrands v and x v^3 use one power law for x per panel.
# On a disk of radius y/16 the relative denominator change is below .44.
# Cauchy's estimate gives a bound for the Simpson remainder.
def quadlo(y,b,x,roll):
 n=max(1,math.ceil(550*float((b-y)/y)))
 h=(b-y)/n
 k=x/(y**6) if roll else x
 def pair(t):
  X=k*t**6 if roll else k
  v=1/(lo(t)+X).sqrt()
  return v,X*v**3
 s=t=zero
 for j in range(2*n+1):
  u,v=pair(y+h*j/2)
  f=1 if j in (0,2*n) else (4 if j%2 else 2)
  s+=f*u;t+=f*v
 # Simpson error = length * panel_size^4 * sup|f''''| / 2880.
 err=(b-y)*(16*h/y)**4/120
 return s*h/6+A(0,(2*err).upper()),t*h/6+A(0,(4*err).upper())
def hfun(y):
 return y**3*(rad0*y+nu0*sum(wi*(((ki*y)**2+m0**2).sqrt()-m0) for ki,wi in zip(ka,wa)))
H0=hfun(y0)
@lru_cache
def high(rtag):
 R=rat(rtag)
 out=[]
 for u in [a('6.5'),a('7.5')]:
  import exploratory as E
  v=a(round(E.brentq(lambda v:E.hh(float(u),v)[1]-float(R),.15,.166),12))
  # The same tangent slope must work at both density endpoints.
  # Integrate f(v) and its v derivative. The square root has no cut on these disks.
  s=t=zero;y=y0
  while y<1093:
   b=amin(y*a('1.001'),A(1093))
   if b>1092.999999999:b=A(1093)
   for i,j in [(0,1),(1,4),(2,1)]:
    z=y+(b-y)*i/2
    D=z**3-y0**3+u*(hfun(z)-H0)
    val=1/(1+v*v*D).sqrt()
    s+=j*val*v*(b-y)/6;t+=j*val**3*(b-y)/6
   y=b
  # Cauchy on radius y/16. Bound |f| by 2*y^-1.5 and |df/dv| by 4* y^-1.5 /v.
  err=a('1.1')*a('.016')**4/120
  s+=A(0,(2*err).upper());t+=A(0,(4*err/v).upper())
  out.append(s-R*v+abs(t-R)*a('.17'))
 # The mass correction uses a first derivative bound and integrates min(1,d y^2) to infinity.
 d=sum(wi*ki*ki for wi,ki in zip(wa,ka))/(2*m0**2)
 E=nu0/a('.133')*a(4)/3*d.sqrt().sqrt()
 return a('1e-15')+out[0]-a('6.5')*(out[1]-out[0]),out[1]-out[0],E
def nuisance(C,dual,highline,cost,threshold):
 b0,b1,E=highline
 assert dual<0 and C<0
 assert abs(C+dual*b0)<30 and abs(dual*b1)<1 and abs(dual*E)<1 and abs(dual)<12
 mean=list(map(a,center))
 S=arb_mat([list(map(a,r)) for r in cc])
 cov=arb_mat([list(map(a,r[1:])) for r in cc[1:]]); Q=cov.inv(); cross=arb_mat([list(map(a,cc[0,1:]))])
 cond=(S[0,0]-(cross*Q*cross.transpose())[0,0])
 reg=cross*Q
 # Two slopes bound the tangent to the positive reciprocal term.
 slopes=[2*dual*r/mean[0]**2 for r in [a('.970'),a('.990')]]
 def val(p):
  b,c,m,rd,rs=p
  om=b+c+nu0*m
  scale=a(light)/(rd*om.sqrt())
  h=2*scale*(C+dual*(b0+b1/om+E*(m-m0)))-2*dual*rs/rd/mean[0]
  dx=b-mean[1];dy=c-mean[2]
  delta=reg[0,0]*dx+reg[0,1]*dy
  h+=Q[0,0]*dx**2+2*Q[0,1]*dx*dy+Q[1,1]*dy**2+cost
  return h,delta
 def mk(p):return p,val(p)
 @lru_cache(None)
 def corner(i,j,l):
  return mk((a(baxis[i]),a(caxis[j]),a(maxis[l]),a(table[l,i,j,0]),a(table[l,i,j,1])))
 @lru_cache(None)
 def avg(u,v):return mk(tuple((a+b)/2 for a,b in zip(u[0],v[0])))
 # The global interpolation bounds include the CMB quadratic diagonal.
 # Upper bounds on second derivatives along b, c and m follow from the product rule.
 bounds=[2*Q[0,0]+a('3000000'),2*Q[1,1]+a('1200000'),a('60')]
 steps=[1,2,4]
 stats=[0,0,0]
 def branch(box,depth=0):
  stats[0]+=1;stats[2]=max(stats[2],depth)
  e=[bounds[j]*(box[t][0][j]-box[0][0][j])**2/8 for j,t in enumerate(steps)]
  L=amin(*(h+s*dt-cond*s*s/4 for _,(h,dt) in box for s in slopes))-sum(e)
  if L>=threshold or sum(e)<a('.003') or depth>20:
   stats[1]+=1;return L
  j=max(range(3),key=lambda j:float(e[j]))
  k=steps[j]
  mid={i:mk(tuple((a+b)/2 for a,b in zip(box[i][0],box[i+k][0]))) for i in range(8) if not i&k}
  return amin(branch([mid[i-k] if i&k else box[i] for i in range(8)],depth+1),
              branch([box[i] if i&k else mid[i] for i in range(8)],depth+1))
 result=A(10**8)
 for i in range(16):
  for j in range(16):
   for l in range(4):
    box=[corner(i+(r&1),j+((r>>1)&1),l+(r>>2)) for r in range(8)]
    result=amin(result,branch(box))
 return result,stats
if __name__=='__main__':
 import time
 t=time.time()
 print(high(993500000000),time.time()-t)
 print(nuisance(a('-6'),a('-10'),high(993500000000),a('-150'),a('-1000')))
