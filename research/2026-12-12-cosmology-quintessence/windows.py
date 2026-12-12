from fit import *
from smoothfit import integrate
from scipy.integrate import quad
# Test windows average ratios to a common fiducial geometry.
widths={.295:.075,.510:.085,.706:.09,.934:.10,1.321:.15,1.484:.28,2.33:.25}
def fid(z):
 q=lambda u:1/np.sqrt(.315*(1+u)**3+.685)
 return np.array([quad(q,0,x)[0] for x in z]),q(z)
@lru_cache(None)
def geometry(case,ng):
 x,g=np.polynomial.legendre.leggauss(ng)
 loc=[];f=[];q=[];p=[]
 for zz in zb:
  h=widths[zz]
  t=np.r_[(x-1)/2,(x+1)/2]
  w=np.tile(g/2,2)
  if case=='triangle':w*=1-abs(t)
  elif case=='uniform':w/=2
  elif case=='narrow':w/=2;h/=3
  u=zz+h*t
  m0,q0=fid(np.array([zz]));m1,q1=fid(u)
  loc.append(u);f.append(w*m0/m1);q.append(w*q0/q1)
 return np.array(loc),np.array(f),np.array(q)
def direct(r,case,ng=96):
 b,c,mass,rd,rs,zs=r['params']
 loc,wm,wq=geometry(case,ng)
 extra=np.expm1((np.ravel(r['ends'])[:,None]+2.e-6*np.array([-40,-12,-4,0,4,12,40])).ravel())
 z=np.unique(np.r_[0,extra[extra>0],loc.ravel(),np.linspace(0,2.7,120)])
 x,g=np.polynomial.legendre.leggauss(14)
 def q(s):return light/rd/np.sqrt(bg(1+s,b,c,mass)+field(np.log1p(s),r))
 dm=np.diff(z)*(q(z[:-1,None]+np.diff(z)[:,None]*(1+x)/2)@g)*.5
 cm=np.r_[0,dm.cumsum()]
 m=np.sum(wm*cm[np.searchsorted(z,loc)],axis=1)
 u=np.sum(wq*q(loc),axis=1)
 pr=np.where(tb=='DM',m,np.where(tb=='DH',u,np.cbrt(zb*m*m*u)))
 return pr
def refit(cat,kind,case,ng=12):
 # The window weights enter the adjoint through both m and q.
 class WindowProblem(Problem):
  def __init__(self):
   self.loc,self.wm,self.wq=geometry(case,ng)
   super().__init__(cat,kind,np.unique(np.r_[t,np.log1p(self.loc.ravel())]),ng=4)
   self.knots=t
   self.wj=np.searchsorted(self.z,np.expm1(np.log1p(self.loc)))
   self.t0=np.log1p(np.r_[self.gz,self.loc.ravel()])
  def geom(self,v):
   t,B,wg,F,T=super().geom(v)
   return t,B,np.r_[self.w,np.zeros(self.loc.size),wg[-64:]],F,T
 r=json.load(open('scratch/'+cat+kind+'.json'))
 t=np.array(r['knots']);x=np.array(r['v'])
 p=WindowProblem()
 # Transform the point adjoint into the window adjoint.
 import inspect,textwrap
 fn=textwrap.dedent(inspect.getsource(Problem.evaluate))
 fn=fn.replace("cm[self.j],q[self.n:self.n+13]","np.sum(cm[self.wj]*self.wm,axis=1),np.sum(q[self.n:-64].reshape(self.loc.shape)*self.wq,axis=1)")
 fn=fn.replace("weights=np.bincount(np.r_[self.j,self.i],np.r_[gm,gs]","gq=(self.wq*gq[:,None]).ravel()\n weights=np.bincount(np.r_[self.wj.ravel(),self.i],np.r_[(self.wm*gm[:,None]).ravel(),gs]")
 fn=fn.replace('np.zeros(77)','np.zeros(self.loc.size+64)').replace('self.n:self.n+13','self.n:-64')
 env=globals().copy();exec(fn,env);WindowProblem.evaluate=env['evaluate']
 lim=bounds+([(-2.,0.),(-4.,1.)] if kind=='CPL' else [(0.,6.)]*max(0,len(t)-1))
 scales=np.r_[np.ones(4),[.06,.20] if kind=='CPL' else (np.minimum(3,.004/np.diff(t)) if len(t) else [])]
 def fun(v):
  f,g=p.evaluate(v*scales);return f,g*scales
 sol=minimize(fun,x/scales,jac=True,bounds=np.array(lim)/scales[:,None],method='L-BFGS-B',options={'maxiter':500,'ftol':2e-13,'gtol':1e-7,'maxcor':15,'maxls':30})
 return dict(total=float(sol.fun),v=(sol.x*scales).tolist(),success=bool(sol.success),nit=sol.nit)
if __name__=='__main__':
 out={}
 for cat in cats:
  out[cat]={}
  for case in ['narrow','triangle','uniform']:
   item={}
   for kind in ['switch','CPL','LCDM']:
    r=json.load(open('scratch/'+cat+kind+'fit.json'))
    pr=direct(r,case,192)
    diff=pr-np.array(r['bao']);db1=pr-db
    val=r['total']-r['chi'][0]+db1@wb@db1
    chk=direct(r,case,384)
    item[kind]=dict(fixed=val,shift=diff.tolist(),fraction=(diff/r['bao']).tolist(),norm=np.sqrt(diff@wb@diff),check=np.max(abs(chk-pr)))
   for name in ['grid','CPL']:
    item[name+'_refit']=refit(cat,name,case,16)
   item['fixed_gap']=item['switch']['fixed']-item['CPL']['fixed']
   item['grid_gap']=item['grid_refit']['total']-item['CPL_refit']['total']
   out[cat][case]=item
   print(cat,case,item['fixed_gap'],item['grid_gap'],item['switch']['norm'],item['switch']['shift'][:3],item['switch']['check'],flush=True)
   Path('windows.json').write_text(json.dumps(out,indent=1))
