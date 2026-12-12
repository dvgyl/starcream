from fit import *
import model,time
from scipy.stats import beta,chi2
from scipy.linalg import solve_triangular
from flint import arb,ctx
ctx.prec=96
def runmc(cat,N,seed):
 base=json.load(open('scratch/'+cat+'LCDMfit.json'))
 z,_,_,W=sn(cat);_,d,o,P=data(cat)
 knots=np.unique(np.r_[np.linspace(0,.10,18),np.linspace(.1,.5,24),np.linspace(.5,1.21,14),np.log1p(zb)])
 knots=knots[np.r_[True,np.diff(knots)>1.e-10]]
 probs={k:Problem(cat,k,knots,3) for k in ['grid','CPL']}
 old=model.data
 # score() uses the simulated means. The parameter coordinates keep the original scales.
 def pair():
  fits=[];ok=[]
  for kind in ['grid','CPL']:
   p=probs[kind];p.last=-1.1
   x=np.r_[base['v'][:4],[-1.,0.] if kind=='CPL' else np.zeros(len(knots)-1)]
   lim=bounds+([(-2.,0.),(-4.,1.)] if kind=='CPL' else [(0.,6.)]*(len(knots)-1))
   sc=np.r_[np.ones(4),[.06,.20] if kind=='CPL' else np.minimum(3,.006/np.diff(knots))]
   def f(v):
    u,j=p.evaluate(v*sc);return u,j*sc
   r=minimize(f,x/sc,jac=True,bounds=np.array(lim)/sc[:,None],method='L-BFGS-B',options={'maxiter':700,'ftol':1.e-11,'gtol':2.e-6,'maxcor':15,'maxls':25})
   fits.append(float(r.fun));ok.append(bool(r.success))
  return [*fits,max(0.,fits[0]-fits[1]),all(ok)]
 obs=pair()
 rng=np.random.default_rng(seed)
 R=np.linalg.cholesky(W)
 J=np.linalg.cholesky(cb)
 K=np.linalg.cholesky(cc)
 draws=[]
 try:
  for it in range(N):
   sim_bao=np.array(base['bao'])+J@rng.standard_normal(13)
   sim_cmb=np.array([base['theta'],*base['params'][:2]])+K@rng.standard_normal(3)
   model.sample=(sim_bao,sim_cmb)
   y=alpha*np.log(base['ms'])+solve_triangular(R.T,rng.standard_normal(len(z)))
   model.data=lambda cat:(z,y,o,P)
   draws.append(pair())
   if it%32==0:print(cat,it,draws[-1],flush=True)
 finally:
  model.data=old;model.sample=None
 k=sum(x[2]>=obs[2] for x in draws)
 delta=.01/4
 ub=1. if k==N else float(beta.ppf(1-delta,k+1,N-k))
 return dict(seed=seed,N=N,observed=obs,knots=knots.tolist(),k=k,upper=ub,not_converged=sum(not x[3] for x in draws),samples=draws)
def rigorous(cat):
 # Stochastic domination under any null mean. Round the rank up to an even number.
 n=len(set(sn(cat)[0]))
 rank=16+max(0,n-1)
 t=max(0,json.load(open('scratch/'+cat+'proof.json'))['lower']-json.load(open('scratch/'+cat+'CPLub.json'))['upper'])
 x=arb(t)/2000000
 summ=term=arb(1)
 for j in range(1,(rank+1)//2):
  term*=x/j;summ+=term
 bnd=summ*(-x).exp()
 return dict(rank=rank,T_lower=t/1.e6,p_upper=min(1,int((bnd*10**10).upper().ceil().unique_fmpz())/1.e10))
if __name__=='__main__':
 for i,cat in enumerate(cats):
  q=runmc(cat,128,47821+i)
  q.update(rigorous(cat))
  Path('scratch/'+cat+'MC.json').write_text(json.dumps(q))
  print(cat,q['observed'],q['k'],q['upper'],q['not_converged'],rigorous(cat),flush=True)

 all_runs={cat:json.loads(Path('scratch/'+cat+'MC.json').read_text()) for cat in cats}
 Path('simulations.json').write_text(json.dumps(all_runs,indent=1))
