"""Fit unrestricted positive expansion histories in the closure of the distance cone."""
import numpy as np
from scipy.linalg import cho_solve, solve
from scipy.optimize import isotonic_regression
from scipy.sparse import csr_matrix
from likelihood import load_samples, load_bao, dump

MAG = 5/np.log(10)
RD_REF = 145.


def ordered_qp(h, g, n, start):
    """Solve a strictly convex quadratic on ordered nodes with free intercepts."""
    active=np.zeros(n-1,dtype=bool) if start is None else start.copy()
    for iteration in range(700):
        starts=np.r_[0,np.where(~active)[0]+1,np.arange(n,len(g))]
        sizes=np.diff(np.r_[starts,len(g)])
        compact=np.add.reduceat(np.add.reduceat(h,starts,axis=0),starts,axis=1)
        coeff=solve(compact,np.add.reduceat(g,starts),assume_a='pos')
        x=np.repeat(coeff,sizes)
        bad=np.diff(x[:n]) < -1.e-10
        if np.any(bad):
            active |= bad
            continue
        grad=h@x-g
        csum=np.cumsum(grad[:n])
        before=np.r_[0.,csum[:-1]]
        dual=np.repeat(before[starts[starts<n]],sizes[starts<n])-csum
        bad=active & (dual[:-1] < -2.e-7)
        if not np.any(bad): return x,active
        # Split the most negative multiplier in each contiguous block.
        for first,size in zip(starts[starts<n],sizes[starts<n]):
            if size>1:
                idx=first+np.argmin(dual[first:first+size-1])
                if bad[idx]: active[idx]=False
    raise RuntimeError('The ordered quadratic fit did not converge.')


class Ordered:
    def __init__(self,sample):
        self.s=sample
        self.zb,k,self.yb,c=load_bao()
        self.zb,self.yb,self.cb=self.zb[k=='DM'],self.yb[k=='DM'],c[np.ix_(k=='DM',k=='DM')]
        if np.any(self.cb!=np.diag(np.diag(self.cb))):raise ValueError('Transverse covariance changed.')
        self.prec=(sample.factor@sample.factor.T if sample.precision else
                   cho_solve((sample.factor,True),np.eye(len(sample.z)),check_finite=False))
        self.ys=np.where(sample.cal,sample.obs-sample.cep,
                         sample.obs-5*np.log10(1+sample.hel))

    def fit(self,branch,ruler=RD_REF):
        s=self.s; flow=~s.cal
        use=branch!='sn'
        z=np.unique(np.r_[s.z[flow],self.zb if use else []])
        n=len(z); m=len(s.z); nb=len(self.zb) if use else 0
        count_intercepts=(int(s.cal.any() or use)+int(branch=='free' and s.cal.any()))
        columns=n+count_intercepts
        calidx=n
        zidx=np.searchsorted(z,s.z[flow])
        col=np.full(m,calidx); col[flow]=zidx
        a=csr_matrix((np.ones(m),(np.arange(m),col)),shape=(m,columns))
        hs=np.asarray((a.T @ self.prec) @ a); gs=a.T@(self.prec@self.ys)
        if use:
            idx=np.searchsorted(z,self.zb); anchor=columns-1
            ab=csr_matrix((np.r_[np.ones(nb),-np.ones(nb)],
                           (np.tile(np.arange(nb),2),np.r_[idx,np.full(nb,anchor)])),
                           shape=(nb,columns))
        ref=self.yb.copy()
        # Initial pooling avoids an ill-conditioned unconstrained split at empty nodes.
        shape=np.zeros(n)
        for i in range(n):
            rows=zidx==i
            shape[i]=np.mean(self.ys[flow][rows]) if np.any(rows) else np.interp(z[i],self.zb,25+5*np.log10(ruler*self.yb)-19.25)
        if not s.cal.any():
            present=np.isin(z,s.z[flow])
            shape[~present]=np.interp(z[~present],z[present],shape[present])
        initial=isotonic_regression(shape).x
        active=np.diff(initial)<1.e-10
        for _ in range(18):
            h,g=hs,gs
            if use:
                weights=(ref/MAG)**2/self.cb.diagonal()
                target=25+5*np.log10(ruler*ref)+MAG*(self.yb/ref-1)
                h=h+(ab.T @ ab.multiply(weights[:,None])).toarray()
                g=g+ab.T@(weights*target)
            x,active=ordered_qp(h,g,n,active)
            if not use: break
            bfit=np.exp((ab@x-25)/MAG)/ruler
            if np.max(abs(bfit-ref))<1.e-10: break
            ref=bfit
        eps=self.ys-a@x
        w_sn=self.prec@eps
        sn_chi=float(eps@w_sn)
        row=dict(branch=branch,chi2_sn=sn_chi,M_B=float(x[calidx]) if s.cal.any() else None,nodes=n,
                 distinct_levels=n-int(active.sum()),z=z.tolist(),t=x[:n].tolist())
        if use:
            resid=self.yb-bfit
            w_b=resid/self.cb.diagonal()*bfit/MAG
            rd=ruler*np.exp((x[anchor]-x[calidx])/MAG) if s.cal.any() else None
            row.update(chi2_bao=float(np.sum(resid**2/self.cb.diagonal())),rd=rd,
                       DM_over_rd=bfit.tolist(),w_b=w_b.tolist(),
                       anchor_product=float(rd*10**(x[calidx]/5)) if rd is not None else None)
        else: row['chi2_bao']=0.
        row['chi2']=sn_chi+row['chi2_bao']
        # Weights correspond to observed minus predicted residuals.
        row['w_sn']=w_sn.tolist()
        return row


if __name__=='__main__':
    work=Ordered(load_samples()['Pcal'])
    rows={}
    for branch in ['sn','free','fixed']:
        row=work.fit(branch);rows[branch]=row
        print(branch,{k:v for k,v in row.items() if k not in ('z','t','w_sn')},flush=True)
    dump('order_fits.json',rows)
