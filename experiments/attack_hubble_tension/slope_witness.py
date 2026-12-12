"""Find dual weights for a continuous relaxation of the log-slope constraint."""
import json
import numpy as np
from scipy.optimize import lsq_linear
from likelihood import C_LIGHT, HERE, dump, load_samples, load_bao

MAG=5/np.log(10)
DEN=10**7
KS=(.5,1.,2.,5.,10.,25.,100.)


def design(z, knots, K):
    return MAG*K*np.clip(z[:,None]-knots[:-1],0,np.diff(knots))


def fit(s,K):
    z,k,data,cov=load_bao()
    z,data,sd=z[k=='DM'],data[k=='DM'],np.sqrt(cov.diagonal()[k=='DM'])
    allz=np.unique(np.r_[s.z[~s.cal],z])
    c0=25+5*np.log10(C_LIGHT/73)
    def offset(zz):return c0+MAG*np.log(-np.expm1(-K*zz)/K)
    knots=np.unique(np.r_[0,allz[::45],z,allz[-1]])
    best=None
    for sweep in range(3):
        # The first parameter is the common magnitude. The second is ln(73/H0)*MAG.
        # The third is 5 log10(rd/145). The remaining coefficients lie between zero and one.
        mat=np.column_stack([np.ones(len(s.z)),~s.cal,np.zeros(len(s.z)),design(s.z,knots,K)])
        mat[s.cal,3:]=0
        y=np.where(s.cal,s.obs-s.cep,s.obs-5*np.log10(1+s.hel)-offset(s.z))
        am=s.whiten(mat); yy=s.whiten(y)
        bm=np.column_stack([np.zeros(len(z)),np.ones(len(z)),-np.ones(len(z)),design(z,knots,K)])
        bo=offset(z)-25-5*np.log10(145)
        lo=np.r_[-23.,-3.,0.,np.zeros(len(knots)-1)];hi=np.r_[-17.,0.,3.,np.ones(len(knots)-1)]
        ref=data.copy()
        for it in range(10):
            weight=ref/(MAG*sd)
            yb=MAG*np.log(ref)+(data-ref)*MAG/ref-bo
            out=lsq_linear(np.vstack([am,bm*weight[:,None]]),np.r_[yy,yb*weight],
                           bounds=(lo,hi),method='bvls',tol=4.e-11,max_iter=500)
            est=out.x
            b=np.exp((bo+bm@est)/MAG)
            if np.max(abs(b-ref))<1.e-8:break
            ref=b
        r=s.whiten(y-mat@est)
        from scipy.linalg import solve_triangular
        w=solve_triangular(s.factor.T,r,lower=False,check_finite=False)
        wb=(data-b)*b/(MAG*sd**2)
        ws=np.rint(w*DEN).astype(np.int64);wi=np.rint(wb*DEN).astype(np.int64)
        wi[0]+=max(0,-wi.sum())
        flow=np.where(~s.cal)[0][0]
        ws[flow]+=max(0,-(ws[~s.cal].sum()+wi.sum()))
        ws[np.where(s.cal)[0][-1]]-=ws.sum()
        weight=np.zeros(len(allz),dtype=np.int64)
        np.add.at(weight,np.searchsorted(allz,s.z[~s.cal]),ws[~s.cal])
        np.add.at(weight,np.searchsorted(allz,z),wi)
        suffix=np.cumsum(weight[::-1])[::-1]/DEN
        dx=np.diff(np.r_[0,allz])
        model=est[1]+design(allz,knots,K)@est[3:]
        modelint=weight@model/DEN
        gap=2*(MAG*K*dx@np.maximum(suffix,0)-modelint)
        chi=float(r@r+np.sum(((data-b)/sd)**2))
        best=(dict(denominator=DEN,sn=ws.tolist(),bao=wi.tolist()),dict(K=K,relaxed_mesh_chi2=chi,
              continuum_support_gap=float(gap),n_knots=len(knots),expected_lower=chi-gap))
        print(K,sweep,len(knots),chi,gap,flush=True)
        if gap<2.e-5:break
        # Add every observed redshift where the optimal slope can switch between its two limits.
        sign=np.sign(suffix);sign[np.abs(suffix)<1.e-7]=0
        switch=allz[:-1][sign[1:]!=sign[:-1]]
        new=np.unique(np.r_[knots,switch])
        if len(new)==len(knots):break
        knots=new
    return best


if __name__=='__main__':
    s=load_samples()['Pcal'];weights={};diag={}
    for K in KS:
        key='K'+str(K).replace('.','p')
        weights[key],diag[key]=fit(s,K)
        dump('slope_weights.json',weights);dump('slope_relaxation.json',diag)
