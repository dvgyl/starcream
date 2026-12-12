"""Check ray-sampling sensitivity. Use the same inputs as replay_extended.py. JSON goes to stdout."""
import contextlib
import sys
with contextlib.redirect_stdout(sys.stderr):
 import replay_extended as src
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve
from pathlib import Path
import json, itertools
import numpy as np

def read_scene(r):
 n=r['N']
 x=np.zeros(n*n+14)
 for i,a in r['x_nonzero']:
  x[i]=a/r['x_denominator']
 return x

def evaluate(a,h,s,r):
 # a = data minus predicted pixels. A positive h raises the prediction.
 i,j=np.array(src.edges).T
 def check(res):
  return np.abs(np.r_[res,res[i]-res[j]])/r
 fixed=check(a-h)
 n=len(a)
 m=np.unique(np.r_[i,j])
 nb=len(m)
 direct=(np.abs(a)-s)/r[:n]
 ix=np.argmax(direct)
 best=max(0.,float(direct[ix]))
 loc=[int(ix)]
 # Shortest paths through the common zero residual and the contrast edges.
 d=np.zeros((nb+1,nb+1))
 d[:nb,-1]=r[m];d[-1,:nb]=r[m]
 d[:nb,:nb]=r[m,None]+r[m][None,:]
 np.fill_diagonal(d,0.)
 for ii,jj,f in zip(i,j,r[n:],strict=True):
  x,y=np.searchsorted(m,[ii,jj])
  d[x,y]=d[y,x]=min(d[x,y],f)
 for k in range(nb+1):
  d=np.minimum(d,d[:,k,None]+d[k,None,:])
 lower=np.r_[a[m]-s[m],0.]
 upper=np.r_[a[m]+s[m],0.]
 u,v=np.triu_indices(nb,1)
 for t,w in zip(u,v):
  z=(abs(a[m[t]]-a[m[w]])-s[m[t]]-s[m[w]])/d[t,w]
  if z>best:
   loc=[int(m[t]),int(m[w])];best=float(z)
 # Construct simultaneous residuals and verify all rows.
 err=a-np.clip(a,-s,s)
 err[m]=np.max(lower[:,None]-best*d,axis=0)[:-1]
 assert np.max(np.abs(a-err)-s)<1e-11
 assert abs(check(err).max()-best)<1e-10
 return dict(fixed_failing_rows=np.flatnonzero(fixed>1).tolist(),fixed_peak=float(fixed.max()),fixed_peak_row=int(np.argmax(fixed)),reoptimized_peak=best,reoptimized_limiter=loc)

def run():
 fp=Path(sys.argv[2])
 ext=json.loads(fp.read_bytes())
 assert ext['reference_sha256']==src.sha(src.J)
 yy,xx=np.mgrid[-85:86,-85:86]
 fg=src.foreground(yy,xx)
 out=[]
 for name,scene in [('wide_N30',ext['fits'][0]),('dense_N28',src.info['dense']['results'][4]),('dense_N30',src.info['dense']['results'][3]),('near_N24',ext['fits'][1]),('free_N28',ext['fits'][2])]:
  n=scene['N']
  x=read_scene(scene)
  shifted='h' in scene
  h=np.array(scene['h'] if shifted else scene['systematic_h'])/(1e9 if shifted else 1e10)
  count=len(h)
  ii,jj=np.array(src.obspts[:count]).T
  v=src.img[ii+src.mid,jj+src.mid]
  s=src.syst[ii+src.mid,jj+src.mid]
  r=np.r_[np.array(ext['measurements']['radii'][:count]),src.A[-8:]]/1e9
  assert np.all(abs(h)<=s+1e-12)
  b0,b1,s0,s1=scene['box_micro']
  b,g=(b0+b1)/2e6,(s0+s1)/2e6
  row=dict(name=name,N=n,b=b,gamma1=g,n_pixels=count,cases=[])
  for order in [2,4,8,16]:
   sm=sum(f*a for f,a in zip(fg,x[-14:-1]))
   sub=(np.arange(order)+.5)/order-.5
   for a,c in itertools.product(sub,repeat=2):
    y,p=src.mapray(yy+a,xx+c,b,g)
    y=y*115/6+(n-1)/2;p=p*115/6+(n-1)/2
    sm+=map_coordinates(x[:n*n].reshape(n,n),[y,p],order=1,mode='grid-constant')/order**2
   pred=fftconvolve(sm,src.kern/src.kern.sum(),mode='valid')[ii+50,jj+50]+x[-1]
   q=evaluate(v-pred,h,s,r)
   q['rays_per_pixel']=order**2
   q['limiter_offsets']=[src.obspts[m] for m in q['reoptimized_limiter']]
   row['cases'].append(q)
   if order==2:assert q['fixed_peak']<=1
   print(name,order,len(q['fixed_failing_rows']),q['fixed_peak'],q['reoptimized_peak'],q['limiter_offsets'],file=sys.stderr,flush=True)
  out.append(row)
 return dict(scope='Pre-event exploratory numerical sensitivity calculation for published discrete scenes. Fixed coefficients, sky, foreground, 5 by 5 foreground samples, signed kernel, masks and allowances. Only the number of source rays per detector pixel changes. This does not re-fit a galaxy, certify continuous optics, or test every solution.',reference_sha256=src.sha(src.J),extended_sha256=src.sha(fp),method=[
 'Rows use the relevant detector order, then the eight differences. For each side length n use offsets (i+0.5)/n-0.5 for i=0 through n-1 on each axis. Use binary64 calculations at the centre of each stated lens box.',
 'Fixed peak is the largest absolute residual divided by its statistical allowance with the original pixel shifts and their shared differences. Reoptimized peak is the minimum of this largest ratio over all shared shifts subject to the original per-pixel systematic limits. Values greater than one fail.',
 'Let a be data minus predictions, s the systematic limits, and e the residual after applying a shift. Then a-s <= e <= a+s. Join each pixel to a zero-residual node by an edge of length its statistical allowance. Join each differenced pair by an edge of length its difference allowance. At statistical multiplier t the allowed residuals satisfy |e_i-e_j| <= t times each edge length. Let d be shortest path length.',
 'The smallest multiplier is the largest positive (lower_i-upper_j)/d_ij over ordered pairs, including the zero node. Necessity follows by summing edge inequalities. Sufficiency follows from the assignment e_j=max_i(lower_i-t*d_ij), which stays in each interval and obeys the edge bounds by the triangle inequality. Only contrast endpoints need extra pair checks. All other paths pass through zero. Reconstruct a full shift vector and recheck every row.'
 ],scenes=out)

if __name__=='__main__':
 print(json.dumps(run(),indent=2))
