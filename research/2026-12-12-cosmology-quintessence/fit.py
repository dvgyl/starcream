from model import *
from scipy.optimize import minimize,brentq
import sys
def suffix(a):return np.cumsum(a[::-1])[::-1]
class Problem:
 def __init__(self,cat,kind,knots=(),ng=4):
  self.cat,self.kind,self.knots,self.ng=cat,kind,np.array(knots),ng
  self.z=np.unique(np.r_[0,zb,data(cat)[0],np.expm1(knots),np.expm1(np.linspace(0,1.21,36))])
  self.j=np.searchsorted(self.z,zb)
  self.i=np.searchsorted(self.z,data(cat)[0])
  x,g=np.polynomial.legendre.leggauss(ng)
  self.gz=(self.z[:-1,None]+np.diff(self.z)[:,None]*((1+x)/2)).ravel()
  self.w=(np.diff(self.z)[:,None]*g/2).ravel()
  self.n=len(self.gz)
  self.t0=np.log1p(np.r_[self.gz,zb])
  self.hx,self.hg=np.polynomial.legendre.leggauss(64)
  self.a=np.log1p(self.z[-1])
  self.last=0.
  self.cache={}
 def geom(self,v):
  b,c,m,th,rd,rs,zs=physpars(v)
  dt=(np.log1p(zs)-self.a)/2
  hi=self.a+(1+self.hx)*dt
  t=np.r_[self.t0,hi]
  y=np.exp(t)
  hj=dt*self.hg*y[-64:]
  return t,bg(y,b,c,m),np.r_[self.w,np.zeros(13),hj],light/rd,rs/rd/th
 def evaluate(self,v,keep=False):
  b,c,mass,th,rd,rs,zs=physpars(v)
  t,B,wg,F,T=self.geom(v)
  if self.kind=='grid':
   idx=np.clip(np.searchsorted(self.knots,t,side='right')-1,0,len(self.knots)-2)
   tau=np.minimum(t,self.knots[-1])-self.knots[idx]
   step=np.diff(self.knots)
   logx=np.r_[0,np.cumsum(v[4:]*step)][idx]+v[4:][idx]*tau
  elif self.kind=='CPL':
   logx=3*((1+v[4]+v[5])*t+v[5]*np.expm1(-t))
  elif self.kind=='LCDM':logx=np.zeros_like(t)
  else:
   ed=v[4:].reshape(-1,2)
   logx=np.zeros_like(t)
   for l,h in ed:logx+=6*(np.maximum(t-l,0)-np.maximum(t-h,0))
  X=np.exp(logx)
  u=self.last
  for it in range(12):
   x0=np.exp(u)
   xx=X*x0
   q=F/np.sqrt(B+xx)
   dq=-.5*q*xx/(B+xx)
   err=wg@q-T
   if abs(err)<2.e-13:break
   u-=np.clip(err/(wg@dq),-2,2)
  if abs(err)>1.e-8:raise ValueError(('theta',v,err))
  self.last=u
  cm=np.r_[0,np.cumsum((wg[:self.n]*q[:self.n]).reshape(-1,self.ng).sum(axis=1))]
  f,res,(gm,gq,gs,wc)=score(self.cat,cm[self.j],q[self.n:self.n+13],cm[self.i],th,b,c)
  weights=np.bincount(np.r_[self.j,self.i],np.r_[gm,gs],minlength=len(cm))
  L=np.r_[np.repeat(suffix(weights[1:]),self.ng),np.zeros(77)]
  dual=-(dq@(L*wg+np.r_[np.zeros(self.n),gq,np.zeros(64)]))/(wg@dq)
  L+=dual
  g=L*wg
  g[self.n:self.n+13]+=gq
  gl=g*dq
  if keep:
   return dict(res,cat=self.cat,kind=self.kind,v=v.tolist(),x0=x0,chi=f.tolist(),total=f.sum(),dual=dual,params=[b,c,mass,rd,rs,zs],eq=v[4:].tolist() if self.kind=='CPL' else [],ends=ed.tolist() if self.kind=='switch' else [],ms=cm[self.i].tolist(),q=q[self.n:self.n+13].tolist(),mb=cm[self.j].tolist())
  deriv=np.zeros_like(v)
  deriv[:3]=scl*wc
  # Use an envelope derivative at fixed X for the angular distance constraint.
  deriv[0]+=dual*T/th*scl[0]
  qB=-.5*g*q/(B+xx)
  for j,scale in enumerate([scl[1],scl[2],.06],1):
   e=1.e-5
   v1=v.copy();v1[j]+=e
   v2=v.copy();v2[j]-=e
   r1=np.array(physpars(v1)[4:])
   r2=np.array(physpars(v2)[4:])
   dr,ds,dz=(r1-r2)/(2*e)
   dB=np.exp(3*t)*scale
   if j==3:dB*=nu*((mass/np.sqrt(mass*mass+(np.exp(t)[:,None]*k)**2))@w)
   ts=np.log1p(zs)
   xs=xx[-1] if self.kind!='CPL' else x0*np.exp(3*((1+v[4]+v[5])*ts+v[5]*np.expm1(-ts)))
   qstar=F/np.sqrt(bg(zs+1,b,c,mass)+xs)
   deriv[j]+=qB@dB-(g@q)*dr/rd+dual*(qstar*dz-T*(ds/rs-dr/rd))
  if self.kind=='grid':
   s=np.bincount(idx,gl,minlength=len(step))
   deriv[4:]=np.bincount(idx,gl*tau,minlength=len(step))+step*np.r_[suffix(s[1:]),0]
  elif self.kind=='CPL':
   deriv[4:]=3*np.array([gl@t,gl@(t+np.expm1(-t))])
  elif self.kind=='switch':
   for j,(l,h) in enumerate(ed):
    deriv[4+2*j]=-6*np.sum(gl[t>l]);deriv[5+2*j]=6*np.sum(gl[t>h])
  return f.sum(),2*deriv
def run(cat,kind,fix=False):
 if kind=='grid':
  t=np.unique(np.r_[np.linspace(0,.14,71),np.linspace(.14,.7,141),np.linspace(.7,1.21,52),np.log1p(np.unique(zb))])
 else:t=[]
 p=Problem(cat,kind,t)
 x=np.r_[.0,.6,-1.,0., [(-.8),-.8] if kind=='CPL' else .02*np.ones(max(0,len(t)-1))]
 lim=bounds[:3]+([(0,0)] if fix else bounds[3:])+([(-2.,0.),(-4.,1.)] if kind=='CPL' else [(0.,6.)]*max(0,len(t)-1))
 # Rescale increments for the trust region of the local solver.
 scales=np.r_[np.ones(4),[.06,.20] if kind=='CPL' else (np.minimum(3,.004/np.diff(t)) if len(t) else [])]
 def fn(v):
  f,g=p.evaluate(v*scales)
  return f,g*scales
 r=minimize(fn,x/scales,jac=True,bounds=np.array(lim)/scales[:,None],method='L-BFGS-B',options={'maxiter':1500,'ftol':1e-15,'gtol':1e-8,'maxcor':22,'maxls':50})
 out=p.evaluate(r.x*scales,True)
 out['knots']=list(t)
 print(cat,kind,r.nit,out['total'],out['chi'],out['v'][:6],out['dual'],r.message,flush=True)
 if len(t):print([(round(float(np.expm1(a)),5),round(float(np.expm1(b)),5),round(float(s),5)) for a,b,s in zip(t,t[1:],out['v'][4:]) if s>1e-4],flush=True)
 Path('scratch/'+cat+kind+('fixed' if fix else '')+'.json').write_text(json.dumps(out))
if __name__=='__main__':
 for cat in cats:
  for kind in ['LCDM','CPL','grid']:run(cat,kind)
