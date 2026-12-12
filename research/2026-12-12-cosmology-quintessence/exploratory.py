from model import *
from scipy.integrate import quad
from scipy.optimize import brentq
y0=3.33
def coef(y):
 h=lambda x:rad*x+nu*(np.sqrt(.06**2+(k*x)**2)-.06)@w
 return y**3*h(y)-y0**3*h(y0)
def hh(u,v):
 d=lambda y:y**3-y0**3+u*coef(y)
 R=quad(lambda y:(1+v*v*d(y))**(-1.5),y0,1093,epsabs=1e-12)[0]
 F=quad(lambda y:v/np.sqrt(1+v*v*d(y)),y0,1093,epsabs=1e-12)[0]
 return F,R
def low(y):return y**3*(1+.000235*y)
def prep(cat):
 r=json.load(open('scratch/'+cat+'switchfit.json'))
 z,d,o,P=data(cat)
 b,c,m,rd,rs,zs=r['params'];om=b+c+float(nu)*m
 A=light/rd/np.sqrt(om)
 ms=np.array(r['ms'])
 a=alpha*P@(alpha*np.log(ms)-d+r['offset'])
 sb=wb@(np.array(r['bao'])-db)
 gm=sb*(tb=='DM')
 gq=sb*(tb=='DH')
 gm[0]=sb[0]*r['bao'][0]*2/(3*r['mb'][0])
 gq[0]=sb[0]*r['bao'][0]/(3*r['q'][0])
 ends=np.expm1(np.array(r['ends']).ravel())
 nodes=np.unique(np.r_[0,zb,z,np.round(ends,10)])
 j=np.searchsorted(nodes,zb)
 k1=np.searchsorted(nodes,z)
 g=np.bincount(np.r_[j,k1],np.r_[gm,a/ms],minlength=len(nodes))
 J=np.bincount(j,gq,minlength=len(nodes))
 H=np.cumsum(g[:0:-1])[::-1]
 xx=r['x0']/om
 for l,h in r['ends']:xx*=np.exp(6*(h-l))
 v0=1/np.sqrt(low(y0)+xx)
 F,R=hh(1/om,v0)
 # analytic gradient of the reference low trajectory
 z0=nodes[:-1]
 x=np.full(len(nodes),r['x0']/om)
 for l,h in r['ends']: x*=np.exp(6*np.clip(np.log1p(nodes)-l,0,h-l))
 v=(low(nodes+1)+x)**(-.5)
 st=(x[1:]>x[:-1]*(1+1.e-10))
 qx,gw=np.polynomial.legendre.leggauss(8)
 y=1+z0[:,None]+np.diff(nodes)[:,None]*(1+qx)/2
 K=(y/(1+z0[:,None]))**(6*st[:,None])
 vi=(low(y)+K*x[:-1,None])**(-.5)
 di=(vi@gw)*.5*np.diff(nodes)
 I=((vi**3*K)@gw)*.5*np.diff(nodes)*x[:-1]
 X=v**3*x
 dual=-(H@I+J@X)/(I.sum()+X[-1]*R)
 print(cat, 'A',A,'u',1/om,'v',v0,'F',F,'R',R,'dual',dual,r['dual'])
 # Tail derivative at left endpoint after a jump.
 L=H+dual
 p=(J*X+np.r_[L*I,dual*X[-1]*R])[::-1].cumsum()[::-1]
 pa=p-J*X
 print('jump values',[(nodes[i],round(p[i],7),round(pa[i],7)) for i in np.searchsorted(nodes,np.round(ends,10))])
 bad=np.where(st,np.maximum(-pa[:-1],-p[1:]),np.maximum(pa[:-1],p[1:]))
 # r is nonincreasing on quiet arcs. Positive tail causes a loss, bounded using differential limits.
 print('cost',np.sum(np.maximum(bad,0)*np.diff(nodes)*3/(1+z0)/X[:-1]*y[:,0]**(-1.5))*2*A,'viol',np.sort(bad)[-10:])
 return r,om,A,v0,R,dual
if __name__=='__main__':
 for cat in cats:prep(cat)
