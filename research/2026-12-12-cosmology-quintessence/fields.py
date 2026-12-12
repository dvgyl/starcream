from model import *
from scipy.special import expit
def trace(cat):
 r=json.loads((Path('certificates')/(cat+'.json')).read_text())['cases']['switch']['reference']
 b,c,m,_,_,zs=r['params']
 width=2e-6
 cuts=np.array(r['ends'])
 extra=np.r_[cuts.ravel(),cuts.mean(axis=1)]
 t=np.unique(np.r_[np.linspace(0,np.log1p(zs),1501),(extra[:,None]+width*np.linspace(-40,40,81)).ravel()])
 t=t[t>=0]
 def values(t):
  g=1.e-10+(6-2.e-10)*sum(expit((t-l)/width)-expit((t-h)/width) for l,h in cuts)
  X=field(t,r)
  assert (g>0).all() and (g<6).all()
  return g,X,-np.sqrt(g*X/(bg(np.exp(t),b,c,m)+X))
 g,X,phi_t=values(t)
 def integral(n):
  x,w=np.polynomial.legendre.leggauss(n)
  u=t[:-1,None]+np.diff(t)[:,None]*(x+1)/2
  return np.r_[0,np.cumsum(np.diff(t)*(values(u)[2]@w)/2)]
 phi=integral(20)
 assert np.all(np.diff(phi)<0)
 wde=g/3-1
 V=X*(1-g/6)
 K=X*g/6
 assert np.min(V)>0 and np.max(abs((V+K)/X-1))<1.e-14
 path=Path('fields');path.mkdir(exist_ok=True)
 np.savetxt(path/(cat+'.csv'),np.stack([np.expm1(t),t,X,g,wde,phi,V,K],axis=1),delimiter=',',header='z,t,X,g,w,phi_over_Mpl,V_over_rho100,K_over_rho100',comments='')
 print(cat,len(t),phi[-1],np.max(np.abs(phi-integral(32))),np.min(V),np.max(V))
if __name__=='__main__':
 for cat in cats:trace(cat)
