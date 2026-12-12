"""Refit a galaxy on the active source support at four quadratures and check a fifth.

Supply the same two positional arguments as for replay_extended.py.
Scientific output goes to standard output. Computation uses binary64 arithmetic.
"""
from check_ray_sampling import *
from scipy.optimize import linprog

ext=json.loads(Path(sys.argv[2]).read_bytes())
scene=ext['fits'][0]
old=read_scene(scene)
nodes=np.nonzero(old[:900])[0]
pix=np.array(src.obspts)
ii,jj=pix.T
v=src.img[ii+src.mid,jj+src.mid]
s=src.syst[ii+src.mid,jj+src.mid]
r=np.array(ext['measurements']['radii'])/1e9
I,J=np.array(src.edges).T
S=np.unique(np.r_[I,J])
Y,X=np.mgrid[-85:86,-85:86]
fg=src.foreground(Y,X)
def images(order):
 # Keep one subpixel lattice for all the source functions.
 rev=np.full(900,-1)
 rev[nodes]=np.arange(len(nodes))
 values=np.zeros((len(nodes),171*171))
 sub=(np.arange(order)+0.5)/order-0.5
 for y,x in itertools.product(sub,repeat=2):
  a,b=src.mapray(Y.ravel()+y,X.ravel()+x)
  a=a*115/6+14.5;b=b*115/6+14.5
  chosen=np.flatnonzero((a>-1)&(a<30)&(b>-1)&(b<30))
  a=a[chosen];b=b[chosen]
  k=np.floor(a).astype(int);p=np.floor(b).astype(int)
  for da,db in itertools.product((0,1),repeat=2):
   u=k+da;w=p+db
   good=(u>=0)&(u<30)&(w>=0)&(w<30)
   dest=rev[np.clip(30*u+w,0,899)]
   loc=good&(dest>=0)
   values[dest[loc],chosen[loc]]+=((1-np.abs(u-a))*(1-np.abs(w-b)))[loc]
 values=values.reshape(-1,171,171)/order**2
 blurred=fftconvolve(np.concatenate([values,fg]),src.kern[None,:,:]/src.kern.sum(),mode='valid',axes=(1,2))
 print('matrix',order,flush=True,file=sys.stderr)
 return blurred[:,ii+50,jj+50].T
def augment(a):
 return np.concatenate([a,a[I]-a[J]],axis=0)
def optimise(M,lock):
 zero=np.zeros(len(M[0]))
 # The common sky equals the lower sky limit. Only source coefficients change on the first attempt.
 o=np.r_[old[nodes],old[900:913]]
 coeff=o.copy()
 y=v+0.015
 take=S.copy()
 for step in range(50):
  raw=y-M@coeff
  eps=np.maximum(np.abs(raw).max(axis=0)/(s+r[:len(y)]),np.ptp(raw,axis=0)/(2*r[:len(y)]))
  eps[take]=-1.
  if step and eps.max()<res.fun+1e-8:break
  take=np.r_[take,np.argsort(-eps)[:10]]
  h=np.zeros((len(y),len(take)))
  h[take,np.arange(len(take))]=1.
  h=augment(h)
  indices=np.r_[take,len(y)+np.arange(8)]
  H=h[indices]
  D=len(o)+len(take)
  mats=[np.c_[augment(m)[indices],H] for m in M]
  mats=np.vstack(mats)
  costs=np.tile(augment(y)[indices],len(M))
  widths=np.tile(r[indices],len(M))
  shiftm=np.c_[np.zeros((len(take),len(o))),np.eye(len(take))]
  K=np.r_[mats,shiftm]
  B=np.r_[costs,np.zeros(len(take))]
  W=np.r_[widths,s[take]]
  A=np.c_[np.r_[K,-K],-np.r_[W,W]]
  U=np.r_[B,-B]
  A=np.r_[A,np.r_[np.ones(len(o)),np.zeros(len(take)+1)][None,:]]
  U=np.r_[U,31.9999]
  bounds=[(0,None)]*len(nodes)+([(f,f) for f in o[-13:]] if lock else [(0,None)]*13)+[(None,None)]*len(take)+[(0,None)]
  res=linprog(np.r_[np.zeros(D),1],A,U,bounds=bounds,method='highs-ds')
  assert res.success
  coeff=res.x[:len(o)]
 else:raise RuntimeError("No fit after fifty passes.")
 shifts=np.clip((raw.max(axis=0)+raw.min(axis=0))*.5,-s*res.fun,s*res.fun)
 shifts[take]=res.x[len(o):-1]
 print('fit',lock,step,res.fun,flush=True,file=sys.stderr)
 return coeff,shifts,res.fun
def run():
 orders=[2,4,8,16]
 M=np.stack([images(j) for j in orders])
 locked=True
 c,h,q=optimise(M,True)
 if q>=.995:
  locked=False
  c,h,q=optimise(M,False)
 den=10**10
 nums=np.rint(c*den).astype(np.int64)
 if locked:
  assert np.all(nums[-13:]==np.rint(old[-14:-1]*den))
 hs=np.rint(h*den).astype(np.int64)
 assert min(nums)>=0 and sum(nums)<=32*den and np.all(abs(hs/den)<=s)
 new=dict(x_nonzero=[[int(j),int(x)] for j,x in zip(np.r_[nodes,900+np.arange(13)],nums) if x]+[[913,-150000000]],systematic_h=hs.tolist(),denominator=den)
 results=[]
 for order,m in zip(orders+[32],list(M)+[images(32)]):
  d=v+0.015-m@(nums/den)
  err=augment(d-hs/den)
  frac=abs(err)/r
  results.append(dict(rays_per_pixel=order**2,held_out=bool(order==32),statistical_max=float(frac.max()),statistical_row=int(frac.argmax()),failing_rows=np.flatnonzero(frac>1).tolist()))
  print(results[-1],flush=True,file=sys.stderr)
 return dict(scope='Numerical pre-event refit. Lens centre b=1.2 arcsec, gamma1=-0.178, N=30. All 6680 valid pixels inside radius 50 and eight original differences. Keep the earlier response, foreground functions, errors, kernel and geometry. Sum of nonnegative amplitudes at most 32. Sky fixed at -0.015. No claim between quadratures, across the rectangle, or for exact continuous optics.',reference_sha256=src.sha(Path(sys.argv[2])),method='Keep the source support of the 30-node extended-aperture scene. Minimize one multiplier on the statistical radii and the systematic shift limits across square source quadratures of side 2, 4, 8 and 16. The sky, source, foreground and one shift per pixel stay the same across all four rules. Compare against side 32 without refitting. Round coefficients and shifts to the stated denominator. Recheck all rows, including the differences with their shared shifts. Data order matches the referenced record. The result is a binary64 numerical witness, without an optimality claim.',foreground_coefficients_unchanged=bool(locked),statistical_and_systematic_training_multiplier=float(q),systematic_max=float(max(abs(hs/den)/s)),amplitude_sum=float(sum(nums)/den),scene=new,checks=results)
if __name__=='__main__':print(json.dumps(run(),separators=(',',':')))
