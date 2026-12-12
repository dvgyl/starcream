"""Integrate each local Gaussian likelihood over mass and all nuisance parameters."""
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.special import expit, logsumexp, ndtr, ndtri
from scipy.stats import qmc

from physics import MASS_NODES

LOG_MIN = .0001


def mass_sum(branch,m):
    dm = .0000749
    split = (0,dm,.002513) if branch=="NO" else (.002484-dm,.002484,0)
    return sum(np.sqrt(m*m+s) for s in split)


class Integral:
    def __init__(self,e,reverse_de=False):
        # Put the truncated dark-energy axes first to reduce the integration variance.
        perm = sorted(range(len(e.free)),key=lambda k: (e.free[k]<8,e.free[k] not in (5,7),
                        -e.free[k] if reverse_de and e.free[k]>=8 else k))
        self.dark_axes=sum(i>=8 for i in e.free)
        self.J=e.J[:,perm]
        self.lo=e.lo[perm]
        self.hi=e.hi[perm]
        self.obs=e.obs
        self.loc=e.loc
        cov=cho_solve(cho_factor(self.J.T@self.J),np.eye(len(perm)))
        self.condition=cov@self.J.T
        self.chol=np.linalg.cholesky(cov)
        self.dim=len(perm)

    def logbox(self,mean,points):
        # Sequential integration of a multivariate normal over a finite box.
        z=np.zeros_like(mean)
        logp=np.zeros(len(z))
        for j in range(self.dim):
            mu=mean[:,j]+z[:,:j]@self.chol[j,:j]
            lo=(self.lo[j]-mu)/self.chol[j,j]
            hi=(self.hi[j]-mu)/self.chol[j,j]
            positive=lo>0
            a=ndtr(np.where(positive,-hi,lo))
            b=ndtr(np.where(positive,-lo,hi))
            width=np.maximum(b-a,1.e-300)
            logp+=np.log(width)
            z[:,j]=np.where(positive,-1.,1.)*ndtri(np.clip(a+points[:,j]*width,1.e-305,1-1.e-16))
        return logp

    def integrate(self,branch,points,log_measure):
        totals=[]
        for prior in ("uniform","log"):
            terms=[]
            for k,(a,b) in enumerate(zip(MASS_NODES[:-1],MASS_NODES[1:])):
                if prior=="uniform":
                    m=a+(b-a)*points[:,0]
                    weight=(b-a)/MASS_NODES[-1]
                else:
                    a=max(a,LOG_MIN)
                    m=a*np.exp(np.log(b/a)*points[:,0])
                    weight=np.log(b/a)/np.log(MASS_NODES[-1]/LOG_MIN)
                left,right=MASS_NODES[k:k+2]
                s0,s1=mass_sum(branch,left),mass_sum(branch,right)
                t=(mass_sum(branch,m)-s0)/(s1-s0)
                off=self.loc[branch][k]
                delta=self.loc[branch][k+1]-off
                # The unconstrained likelihood at the conditional nuisance extremum.
                a0=self.obs-off
                x0=self.condition@a0
                dx=self.condition@delta
                r0=a0-self.J@x0
                dr=delta-self.J@dx
                chi=r0@r0-2*t*(r0@dr)+t*t*(dr@dr)
                mean=x0[None,:]-t[:,None]*dx
                logp=self.logbox(mean,points[:,1:])
                terms.append(np.log(weight)+logsumexp(-.5*chi+logp+log_measure)-np.log(len(t)))
            totals.append(float(logsumexp(terms)))
        return np.array(totals)


def bayes(e,seed,power=8,reps=4,*,tail_power=1,reverse_de=False):
    obj=Integral(e,reverse_de)
    draws=[]
    for k in range(reps):
        u=qmc.Sobol(obj.dim+1,scramble=True,seed=seed+7919*k).random_base2(power)
        measure=0.
        if tail_power>1 and obj.dark_axes>1:
            # Place more quadrature points near both ends of each leading dark-energy
            # coordinate. The Jacobian preserves the uniform integration measure.
            coords=np.clip(u[:,1:obj.dark_axes],1.e-15,1.-1.e-15)
            logit=tail_power*(np.log(coords)-np.log1p(-coords))
            measure=np.sum(np.log(tail_power)-np.logaddexp(0.,logit)-np.logaddexp(0.,-logit)
                           -np.log(coords)-np.log1p(-coords),axis=1)
            u[:,1:obj.dark_axes]=expit(logit)
        draws.append([obj.integrate(b,u,measure) for b in ("NO","IO")])
    a=np.array(draws)
    ratio=np.exp(logsumexp(a[:,0,:],axis=0)-logsumexp(a[:,1,:],axis=0))
    logratio=a[:,0,:]-a[:,1,:]
    se=logratio.std(axis=0,ddof=1)/np.sqrt(reps)
    return dict(uniform=float(ratio[0]),log=float(ratio[1]),se_log_uniform=float(se[0]),
                se_log_log=float(se[1]),sobol_points_per_mass_interval=2**power,replicates=reps,
                tail_power=tail_power,reverse_dark_energy_axes=reverse_de)

