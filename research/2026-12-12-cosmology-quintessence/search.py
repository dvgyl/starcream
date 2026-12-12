from fit import *
from scipy.optimize import differential_evolution
from smoothfit import integrate
def search(cat,kind,seed,mfix=False):
 p=Problem(cat,kind,ng=3)
 bds=bounds[:3]+([(0,0)] if mfix else bounds[3:])+([(-2,0),(-4,1)] if kind=='CPL' else [])
 def obj(x):
  if kind=='CPL' and sum(x[4:])>0:return 1e6+1e6*sum(x[4:])
  try:
   f,g=p.evaluate(x)
   if not np.isfinite(f):return 1.e9
   return f
  except ValueError:return 1.e9
 res=differential_evolution(obj,bds,tol=.00000005,polish=False,seed=seed,init='latinhypercube',popsize=7,maxiter=75)
 sc=np.array([1,1,1,1]+([.06,.2] if kind=='CPL' else []))
 def loc(y):
  f,g=p.evaluate(y*sc)
  return f,g*sc
 r=minimize(loc,res.x/sc,jac=True,method='L-BFGS-B',bounds=np.array(bds)/sc[:,None],options={'ftol':1e-15,'gtol':1e-8,'maxiter':300})
 fit=integrate(cat,p.evaluate(r.x*sc,True),gl=True)
 assert fit['xfrac']<1e-7
 ref=json.load(open('scratch/'+cat+kind+'fit.json'))['total']
 print(cat,kind,seed,res.nfev,res.fun,fit['total'],fit['total']-ref,fit['v'],flush=True)
 return dict(seed=seed,calls=res.nfev,de=res.fun,polished=fit['total'],difference=fit['total']-ref,v=fit['v'])
if __name__=='__main__':
 out={}
 for cat in cats:
  out[cat]={k:[search(cat,k,seed) for seed in [7181,33737]] for k in ['LCDM','CPL']}
  Path('global_search.json').write_text(json.dumps(out,indent=2))
