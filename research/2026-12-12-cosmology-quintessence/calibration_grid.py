from grid import early
from model import *
from scipy.optimize import differential_evolution
import camb
def validate(b,c,m):
 (rd,rs,zs),p,r=early(b,c,m)
 out=rulers(b,c,m)
 z=np.expm1(np.linspace(0,np.log1p(zs),180))
 D=r.get_background_densities(1/(z+1))
 B=sum(D[s] for s in ['baryon','cdm','photon','neutrino','nu'])*(1+z)**4*light**2/3
 err=np.max(np.abs(bg(1+z,b,c,m)/B-1))
 return [(out[0]/rd-1),(out[1]/rs-1),(out[2]/zs-1),err]
if __name__=='__main__':
 rng=np.random.default_rng(90182)
 val=[validate(b,c,m) for b,c,m in rng.uniform([baxis[0],caxis[0],.06],[baxis[-1],caxis[-1],.3],size=(256,3))]
 checks={}
 for cat in cats:
  checks[cat]={}
  for kind in ['LCDM','switch','CPL']:
   r=json.load(open('scratch/'+cat+kind+'fit.json'))
   b,c,m,rd,rs,zs=r['params']
   delta=validate(b,c,m)
   H0=r['H0']
   (dr,sr,star),p,cm=early(b,c,m)
   # Independently integrate the interpolated field against CAMB's homogeneous species.
   edges=np.unique(np.r_[0,np.array(r['ends']).ravel(),np.linspace(0,np.log1p(star),200)])
   x,g=np.polynomial.legendre.leggauss(32)
   t=(edges[:-1,None]+np.diff(edges)[:,None]*(1+x)/2).ravel()
   y=np.exp(t)
   den=cm.get_background_densities(1/y)
   B=sum(den[s] for s in ['baryon','cdm','photon','neutrino','nu'])*y**4*light**2/3
   dm=light/dr/np.sqrt(B+field(t,r))*y
   ang=(sr/dr)/(np.diff(edges)@(dm.reshape(-1,len(g))@g)/2)
   checks[cat][kind]=dict(relative=delta,theta_CAMB_species=ang,pull=(ang-r['theta'])/scl[0])
 print('max truncation',np.max(np.abs(val),axis=0),'angle shifts',max(abs(j['pull']) for i in checks.values() for j in i.values()))
 Path('gridcheck.json').write_text(json.dumps(dict(camb=camb.__version__,seed=90182,N=256,max_relative=np.max(np.abs(val),axis=0).tolist(),points=checks),indent=1))
