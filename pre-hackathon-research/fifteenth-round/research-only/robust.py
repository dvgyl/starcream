"""Uniform upper scores for all admissible common laws."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from scipy.optimize import minimize
import solver as s
from shared_pilot import joint,limits,unpack
import gzip,json

def starts():
    out=[s.snfit['x']]
    for path in ('common-A-10.json.gz','common-B-10.json.gz','mean-40000-40000.json.gz','mean-20000-0.json.gz','mean-60000-0.json.gz'):
        r=json.load(gzip.open(Path(__file__).resolve().parents[1]/'records'/path,'rt'))
        for key in ('free','long'):
            out.append(unpack(r[key]['upper'])['x'])
    return out

def robust(J,X,free,verbose=False):
    # Use the union of the breaks in several feasible ordered solutions.
    active=np.max(np.diff(np.array(X)[:,:s.N],axis=1),axis=0)<1e-10
    a,sizes,Hc=s.compressed(active)
    m=len(a)-1;idx=np.repeat(np.arange(m+1),sizes)
    x0=np.mean(X,axis=0)[a]
    rhs=np.add.reduceat(s.rhs,a)-Hc@x0
    if free:x0=np.r_[x0,-19.4]
    dim=len(x0)
    support=[];row=[];sign=[];which=[]
    for j,A in enumerate(J):
        for d in (0,1):
            f=1-2*d
            coll={}
            for k,pair in enumerate(A):
                if not pair[d]:continue
                i,l,alpha=pair[d][:3]
                i=idx[i];l=idx[l];alpha=float(alpha) if l!=i else 0
                if (i,l) not in coll or f*alpha<f*coll[i,l][0]:
                    coll[i,l]=(alpha,k)
            for (i,l),(alpha,k) in coll.items():
                u=np.zeros(m);u[i]=1-alpha;u[l]+=alpha
                support.append(u);row.append(j);sign.append(f);which.append(k)
    support=np.array(support);row=np.array(row);sign=np.array(sign)
    sf=0.02
    gain=sign/np.sqrt(s.V[row])
    if verbose:print('dim',m,len(support))
    def loss(v):
        d=v[:m+1]*sf
        return d@(Hc@d-2*rhs)+v[dim:]@v[dim:]
    def grad(v):
        g=v*2
        g[:m+1]=(Hc@(v[:m+1]*sf)-rhs)*(2*sf)
        if free:g[m+1]=0
        return g
    def cons(v):
        t=x0+v[:dim]*sf
        D=np.exp((t[:m]-t[-1]-25)/s.K)/145
        return np.r_[np.diff(t[:m])/sf,(support@D-s.y[row])*gain+v[dim:][row]]
    const=np.zeros((m-1+len(row),dim+6))
    const[np.arange(m-1),np.arange(m-1)]=-1
    const[np.arange(m-1),np.arange(m-1)+1]=1
    const[np.arange(len(row))+m-1,dim+row]=1
    def jac(v):
        t=x0+v[:dim]*sf
        D=np.exp((t[:m]-t[-1]-25)/s.K)/145
        g=const.copy()
        part=(gain*sf/s.K)[:,None]*(support*D)
        g[m-1:,:m]=part;g[m-1:,dim-1]=-part.sum(1)
        return g
    v=np.r_[np.zeros(dim),np.ones(6)]
    q=minimize(loss,v,jac=grad,method='SLSQP',constraints={'type':'ineq','fun':cons,'jac':jac},
               options={'ftol':1e-10,'maxiter':300})
    t=x0+q.x[:dim]*sf
    X0=t[idx];X0[:s.N]=np.maximum.accumulate(X0[:s.N])
    x=np.r_[X0,t[-1]]
    D=np.exp((x[:s.N]-x[-1]-25)/s.K)/145
    e=s.observed-x[s.ids];ws=s.prec@e;sn=e@ws
    penalties=[max(limits(j,A,D)[2]) for j,A in enumerate(J)]
    print('robust',free,sn+sum(penalties),sn,penalties,q.message,q.nit,flush=True)
    val=cons(q.x)[m-1:]
    for j,k,n,sl in zip(row,which,sign,val):
        if sl<1.e-6 and verbose:print('active',j,k,n,J[j][k])
    return dict(x=x,ws=ws,sn=sn,penalties=penalties,D=D,score=sn+sum(penalties))
if __name__=='__main__':
    s.start()
    E=s.choices(s.z.tolist(),s.centers.tolist(),40000)
    J=joint(E)
    X=starts()
    for fr in (True,False):
        robust(J,X,fr,True)
