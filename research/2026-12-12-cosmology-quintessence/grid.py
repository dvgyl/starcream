from pathlib import Path
import json,numpy as np
from scipy.special import roots_laguerre
import camb
D=Path('../Starcream/datasets/cosmology')
G=np.load(D/'camb_grid.npy').reshape(9,9,5)
xs=np.round(np.linspace(G[0,0,0],G[-1,0,0],17),14)
ys=np.round(np.linspace(G[0,0,1],G[0,-1,1],17),14)
ms=[.06,.12,.18,.24,.30]
def early(b,c,m):
 p=camb.set_params(ombh2=b,omch2=c,H0=67.5,mnu=m,nnu=3.044,num_massive_neutrinos=1)
 r=camb.get_background(p)
 d=r.get_derived_params()
 return np.array([d['rdrag'],d['rstar'],d['zstar']]),p,r
if __name__=='__main__':
 a=np.zeros((len(ms),17,17,3))
 for i,m in enumerate(ms):
  for j,b in enumerate(xs):
   for k,c in enumerate(ys):
    a[i,j,k]=early(b,c,m)[0]
 print('archived grid',np.max(np.abs(a[0,::2,::2]-G[:,:,2:]),axis=(0,1)))
 _,p,r=early(.02223,.1192,.06)
 d=r.get_background_densities(np.array([1.e-8]))
 rad=(d['photon']+d['neutrino'])[0]*2997.92458**2/3
 rel=d['nu'][0]*2997.92458**2/3
 # Match non-relativistic density and the relativistic limit.
 t,h=roots_laguerre(12)
 h*=t**2/(1+np.exp(-t))
 h/=h.sum()
 u=p.omnuh2/.06/np.sqrt(1+(t*rel/(p.omnuh2*(h@t)))**2)@h
 b=t*rel/(u*(h@t))
 print('massive',u,rad,rel)
 out=dict(b=xs.tolist(),c=ys.tolist(),mass=ms,rulers=a.round(11).tolist(),rad=round(rad,15),nu=round(u,14),weights=h.round(16).tolist(),mom=b.round(16).tolist())
 Path('grid.json').write_text(json.dumps(out,separators=(',',':')))
