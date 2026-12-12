"""Compute a conservative Monte Carlo rank test by stochastic domination."""
from pathlib import Path
import json
import numpy as np
from flint import arb,ctx
ctx.prec=128
if __name__=='__main__':
 out={}
 for j,cat in enumerate(['BAO','Pantheon','Dovekie','Union']):
  cert=json.loads((Path('certificates')/(cat+'.json')).read_text())['cases']
  rank=16+max(0,len(set(cert['switch']['reference']['ms']))-1)
  t=max(0,cert['switch']['bound']['lower']-cert['CPL']['primal']['upper'])
  seed=992701+j
  rng=np.random.default_rng(seed)
  N=262143
  draws=rng.chisquare(rank,N)
  k=int((draws>=np.nextafter(t/1.e6,-np.inf)).sum())
  # For a simultaneous upper bound use a binomial Chernoff inequality.
  p=1000000
  if 0<k<N:
   f=arb(k)/N
   for m in range(int(1000000*k/N)+1,1000000):
    q=arb(m)/1000000
    kl=f*(f/q).log()+(1-f)*((1-f)/(1-q)).log()
    if (-N*kl).exp()<arb(1)/400:
     p=m;break
  out[cat]=dict(rank=rank,seed=seed,N=N,T_millionths=t,exceedances=k,rank_numerator=k+1,rank_denominator=N+1,rank_p=(k+1)/(N+1),simultaneous_upper=p/1000000)
  print(cat,out[cat])
 Path('uniform_mc.json').write_text(json.dumps(out,indent=1))
