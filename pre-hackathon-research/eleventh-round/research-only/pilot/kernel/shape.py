exec(open('ext.py').read().rsplit("if __name__==",1)[0])
import scipy.signal as ss
Kx=np.zeros((71,71))
for (i,j),t in K.items():Kx[35+i,35+j]=float(t)
ax,bx=np.mgrid[-50:51,-50:51]
def polygon(k,m=0):
 xs=np.ones((101,101),bool)
 for a,b,c in facets([p for p,t in k.items()if t>0]):xs&=(a*ax+b*bx<=(1+m)*c+1e-6)
 return xs
from scipy.ndimage import binary_dilation
def ratios(W,k):
 p=np.maximum(Kx,0)
 n=np.zeros_like(p)
 for e,t in k.items():
  if t<0:n[e[0]+35,e[1]+35]=-float(t)
 z=ss.fftconvolve
 a=z(W,p);b=z(W,n)
 e=z(W!=0,p!=0);f=z(W!=0,n!=0)
 touched=((e>.5)|(f>.5))
 idx=(a>0)&touched
 ratio=a[idx]/np.maximum(b[idx],1e-50)
 A=np.min(a[touched])
 big=np.max(b[(e<.5)&(f>.5)])if ((e<.5)&(f>.5)).any() else 0
 return [W.sum(),int((touched&(a<0)).sum()),int(((e<.5)&(f>.5)).sum()),'%.3g'%big,'%.4g'%A,'%.4g'%ratio.min(), np.max((ax*ax+bx*bx)[W!=0])]
if __name__=='__main__':
 E=exterior(K);keep={p:t for p,t in K.items()if p not in E}
 trim={p:t for p,t in K.items()if t>0 or t<=-F('1e-10')}
 for f in [0,.05,.1,.2,.28,.3]:
  X=polygon(K,f)
  print(f,ratios(X,keep),ratios(X,trim),flush=True)
 Y=polygon(K)
 for r in [4,8,12,16,20,24,28,32]:
  W=Y.astype(float)+((ax+bx)%2*2-1)*5*(ax*ax+bx*bx<=r*r)
  print(r,ratios(W,keep),ratios(W,trim),flush=True)
