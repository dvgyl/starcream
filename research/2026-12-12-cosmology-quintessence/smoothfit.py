from fit import *
from scipy.integrate import quad
from scipy.special import expit
from scipy.optimize import least_squares
def initial(cat):
 r=json.load(open('scratch/'+cat+'grid.json'))
 ed=[]
 for l,h,s in zip(r['knots'],r['knots'][1:],r['v'][4:]):
  if s<1e-4:continue
  if not ed or l>ed[-1][1]+1.e-8:ed.append([l,h,0])
  ed[-1][1]=h;ed[-1][2]+=(h-l)*s/6
 out=[];lim=bounds[:]
 for l,h,d in ed:
  if abs(np.expm1(h)-.51)<1e-7 or abs(np.expm1(h)-.295)<1e-7:
   out+=[h-d,h];lim+=[(l-.005,h),(h,h)]
  elif l==0:out+=[0,d];lim+=[(0,0),(d-.004,d+.004)]
  else:
   j=(l+h-d)/2
   out+=[j,j+d]
   lim+=[(max(l-.007,0),min(j+.004,h)),(max(j,l),h+.007)]
 return np.r_[r['v'][:4],out],lim
def optimize(cat):
 x,lim=initial(cat)
 sc=np.r_[np.ones(4),.003*np.ones(len(x)-4)]
 def fn(t):
  v=t*sc
  p=Problem(cat,'switch',np.unique(v[4:]),ng=4)
  f,g=p.evaluate(v)
  return f,g*sc
 r=minimize(fn,x/sc,jac=True,method='L-BFGS-B',bounds=np.array(lim)/sc[:,None],options={'ftol':1e-15,'gtol':1e-9,'maxiter':500,'maxls':40})
 v=r.x*sc
 print(cat,fn(r.x),np.expm1(v[4:]),r.nit,flush=True)
 assert np.all(np.diff(v[4:])>=0)
 return Problem(cat,'switch',v[4:],ng=8).evaluate(v,True)
def integrate(cat,r,gl=False):
 b,c,mass,th,rd,rs,zs=physpars(np.array(r['v']))
 z=sn(cat)[0]
 cts=np.ravel(r['ends'])
 edges=np.r_[0,zb,z,zs]
 if len(cts):
  extra=np.expm1((cts[:,None]+2e-6*np.array([-40,-12,-4,0,4,12,40])).ravel())
  edges=np.r_[edges,extra[extra>0]]
 nodes=np.unique(np.r_[edges,np.expm1(np.linspace(0,np.log1p(zs),100)[:-1])])
 def q(z):return light/rd/np.sqrt(bg(z+1,b,c,mass)+field(np.log1p(z),r))
 if gl:
  x,g=np.polynomial.legendre.leggauss(20)
  vals=nodes[:-1,None]+np.diff(nodes)[:,None]*((1+x)/2)
  dm=(q(vals)@g)*np.diff(nodes)*.5
 else:
  dm=[quad(q,float(l),float(h),epsabs=1.e-13,epsrel=3.e-13)[0] for l,h in zip(nodes,nodes[1:])]
 cm=np.r_[0,np.cumsum(dm)]
 mb=cm[np.searchsorted(nodes,zb)]
 ms=cm[np.searchsorted(nodes,z)]
 qv=q(zb)
 th=rs/rd/cm[-1]
 f,res,(gm,gq,gs,wc)=score(cat,mb,qv,ms,th,b,c)
 result=dict(r,**res,chi=f.tolist(),total=f.sum(),ms=ms.tolist(),q=qv.tolist(),mb=mb.tolist(),mstar=cm[-1],xfrac=field(np.log1p(zs),r)/bg(1+zs,b,c,mass),H0=100*np.sqrt(r['x0']+bg(1,b,c,mass)))
 return result
if __name__=='__main__':
 for cat in cats:
  for kind in ['LCDM','CPL','switch']:
   f=optimize(cat) if kind=='switch' else json.load(open('scratch/'+cat+kind+'.json'))
   r=integrate(cat,f);s=integrate(cat,f,True)
   print(cat,kind,r['total'],r['total']-s['total'],r['xfrac'],r['H0'],r['chi'],flush=True)
   assert abs(r['total']-s['total'])<1.e-7
   r['check']=s['total']
   Path('scratch/'+cat+kind+'fit.json').write_text(json.dumps(r))
