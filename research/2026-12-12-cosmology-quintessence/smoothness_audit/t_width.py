import json,time,numpy as np
from fit_width import *
np.seterr(all='ignore')
P=Problem('Pantheon')
lref=json.loads((RES/'certificates'/'Pantheon.json').read_text())['cases']['LCDM']['reference']
rng=np.random.default_rng(1)
p=np.r_[lref['params'][:3],np.log(lref['x0']),np.clip(rng.uniform(0,2,NK_),0,6)]; p[-1]=0
v,G=P.evaluate(p)
for k in [3,10,50,200,350]:
    e=1e-6;pp=p.copy();pp[k]+=e;pm=p.copy();pm[k]-=e
    print(k,G[k],(P.evaluate(pp,False)-P.evaluate(pm,False))/(2*e))
p0=np.r_[lref['params'][:3],np.log(lref['x0']),np.zeros(NK_)]
print('LCDM via width engine',P.evaluate(p0,False),'ref',lref['total'])
h=WidthHistory(p); r=chi2_quad('Pantheon',P.sn,h,*p[:3]); print('rand: engine',v,'quad',r['total'],'diff',v-r['total'])
t0=time.time(); p1,v1,viol,nit,msg=fit(P,p0+np.r_[0,0,0,0,np.full(NK_,0.01)],6/0.1,maxiter=300); print('fit',v1,viol,nit,msg,time.time()-t0)
