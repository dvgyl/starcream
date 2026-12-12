"""Fit bounded logarithmic expansion slopes and explicit local steps."""
import json
import numpy as np
from scipy.linalg import cholesky
from scipy.optimize import least_squares, minimize_scalar
from scipy.special import roots_legendre
from likelihood import C_LIGHT, HERE, bao_vector, dump, load_bao, load_samples, white

MAG=5/np.log(10)
KNOTS=np.array([0,.005,.01,.015,.023,.035,.05,.075,.10,.15,.22,.295,.38,.44,.51,
                .60,.706,.82,.934,1.12,1.321,1.484,1.73,2.,2.33])
GLX,GLW=roots_legendre(28)


def exprel(x):
    small=abs(x)<.002
    v=np.empty_like(x); d=np.empty_like(x)
    q=x[small]
    v[small]=1+q*(.5+q*(1/6+q*(1/24+q/120)))
    d[small]=.5+q*(1/3+q*(1/8+q*(1/30+q/144)))
    q=x[~small]
    v[~small]=np.expm1(q)/q
    d[~small]=(np.exp(q)*(q-1)+1)/q**2
    return v,d


class Slopes:
    def __init__(self,s,knots):
        self.s=s
        self.zb,self.kind,self.y,cov=load_bao()
        self.chol=cholesky(cov,lower=True)
        self.z=np.r_[s.z,self.zb]
        self.k=knots;self.l=np.diff(knots)
        self.idx=np.clip(np.searchsorted(knots,self.z,side='right')-1,0,len(self.l)-1)
        self.local=self.z-knots[self.idx]
        self.last=None

    def residual(self,x):
        if self.last is not None and np.array_equal(self.last,x):return self.value
        h=73*np.exp(x[0]);rd=145*np.exp(x[1]);slope=x[2:]
        q=C_LIGHT/h*np.exp(-np.r_[0,np.cumsum(self.l*slope)[:-1]])
        full,df=exprel(-slope*self.l)
        integ=q*self.l*full
        dc=np.r_[0,np.cumsum(integ)]
        idx=self.idx
        part,dp=exprel(-slope[idx]*self.local)
        d=dc[idx]+q[idx]*self.local*part
        dh=q[idx]*np.exp(-slope[idx]*self.local)
        kg=np.arange(len(slope))[None,:]
        dx=np.where(kg<idx[:,None],-q*self.l**2*df-self.l*(d[:,None]-dc[1:]),0.)
        dx[np.arange(len(d)),idx]=-q[idx]*self.local**2*dp
        jl=np.column_stack([-np.ones(len(d)),np.zeros(len(d)),dx/d[:,None]])
        jh=np.column_stack([-np.ones(len(d)),np.zeros(len(d)),
                         -np.clip(self.z[:,None]-self.k[:-1],0,self.l)])
        m=len(self.s.z)
        sn,mb=self.s.profile(d[:m])
        j=jl[:m].copy();j[self.s.cal]=0.
        j=self.s.whiten(MAG*j)
        j-=np.outer(self.s.unit,self.s.unit@j)
        pred=bao_vector(self.zb,self.kind,d[m:]/rd,dh[m:]/rd)
        jb=np.where((self.kind=='DM')[:,None],jl[m:],np.where((self.kind=='DH')[:,None],
                             jh[m:],(2*jl[m:]+jh[m:])/3))
        jb[:,1]=-1.
        br=white(self.chol,pred-self.y)
        self.last=x.copy()
        self.value=(np.r_[sn,br],np.vstack([j,white(self.chol,pred[:,None]*jb)]))
        self.parts=dict(H0=float(h),rd=float(rd),M_B=mb,sn=float(sn@sn),bao=float(br@br),
                        **self.s.split(d[:m]))
        return self.value

    def fit(self,K,start=None):
        lo=np.r_[0.,0.,np.full(len(self.l),-K)];hi=np.r_[.45,.45,np.full(len(self.l),K)]
        x=np.r_[0.,0.,np.full(len(self.l),min(.48,K*.85))]
        if start:
            x[:2]=start['x'][:2]
            old=np.array(start['knots'])
            x[2:]=np.interp((self.k[:-1]+self.k[1:])/2,(old[:-1]+old[1:])/2,start['x'][2:])
        # For large K a second start helps when the active slopes change sign.
        res=least_squares(lambda a:self.residual(a)[0],np.clip(x,lo+1.e-10,hi-1.e-10),
                          jac=lambda a:self.residual(a)[1],bounds=(lo,hi),x_scale='jac',
                          ftol=4.e-10,xtol=1.e-9,gtol=1.e-7,max_nfev=220)
        self.residual(res.x)
        return dict(K=K,knots=self.k.tolist(),x=res.x.tolist(),chi2=float(2*res.cost),
                    optimality=float(res.optimality),nfev=res.nfev,**self.parts)


def lcdm_integral(z,om):
    a=z[:,None]*(GLX+1)/2
    return z/2*((1+om*((1+a)**3-1))**(-.5)@GLW)


def step_fit(s,zstep,h0=None,free_rd=False,outer_h=None):
    zb,kind,data,cov=load_bao();chol=cholesky(cov,lower=True)
    allz=np.r_[s.z,zb];n=len(s.z)
    def residual(x,report=False):
        h,om,rd=x
        integral=lcdm_integral(allz,om)
        cut=lcdm_integral(np.minimum(allz,zstep),om)
        # A zero step recovers the outer model for all positive redshifts.
        dm=C_LIGHT*(integral/h+cut*(1/(h0 or h)-1/h))
        hz=np.sqrt(1+om*((1+zb)**3-1))*np.where(zb<zstep,h0 or h,h)
        b=white(chol,bao_vector(zb,kind,dm[n:]/rd,C_LIGHT/(hz*rd))-data)
        r,mb=s.profile(dm[:n])
        if report:
            return dict(zstep=float(zstep),outer_H0=float(h),inner_H0=float(h0 or h),
                        Omega_m=float(om),rd=float(rd),M_B=mb,sn=float(r@r),bao=float(b@b),
                        chi2=float(r@r+b@b),delta_H_fraction=float((h0 or h)/h-1),
                        equivalent_mag=float(5*np.log10((h0 or h)/h)),
                        **(s.split(dm[:n]) if s.cal.any() else {}))
        return np.r_[r,b]
    start=np.array([69.,.31,146.]);low=np.array([50.,.12,110 if free_rd else 145.]);high=np.array([85.,.55,165.])
    if outer_h is not None:
        res=least_squares(lambda v:residual(np.r_[outer_h,v]),start[1:],bounds=(low[1:],high[1:]),
                          ftol=1.e-11,xtol=1.e-11,x_scale='jac')
        return residual(np.r_[outer_h,res.x],True)
    res=least_squares(residual,start,bounds=(low,high),ftol=1.e-11,xtol=1.e-11,x_scale='jac')
    return residual(res.x,True)


def main():
    samples=load_samples();p=samples['Pcal']
    rows={}
    for name,knots in [('coarse',KNOTS),('fine',np.sort(np.r_[KNOTS,(KNOTS[:-1]+KNOTS[1:])/2]))]:
        s=Slopes(p,knots);seq=[]
        for K in [.5,1.,2.,5.,10.,25.,100.]:
            start=(rows['coarse'][len(seq)] if name=='fine' else seq[-1] if seq else None)
            row=s.fit(K,start)
            seq.append(row);print(name,K,row['chi2'],row['H0'],row['rd'],row['optimality'],flush=True)
            rows[name]=seq;dump('smooth_fits.json',rows)
    out={}
    for name,s in samples.items():
        cases={'long_ruler':step_fit(s,0),'free_ruler':step_fit(s,0,free_rd=True)}
        cases['steps']=[step_fit(s,v,73.) for v in [.01,.023,.05,.10]]
        if name=='Pcal':
            grid=np.unique(np.r_[np.geomspace(.001,.02,9),np.linspace(.02,.28,27),.33,.40,.49])
            scan=[step_fit(s,v,73) for v in grid]
            idx=int(np.argmin([r['chi2'] for r in scan]))
            opt=minimize_scalar(lambda z:step_fit(s,z,73)['chi2'],
                      bounds=(grid[max(0,idx-1)],grid[min(len(grid)-1,idx+1)]),method='bounded')
            cases['scan']=scan;cases['best_step']=step_fit(s,opt.x,73)
        out[name]=cases;dump('steps.json',out)
        print('steps',name,[(round(r['zstep'],3),round(r['chi2'],2)) for r in cases['steps']],flush=True)


if __name__=='__main__':main()
