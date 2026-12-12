"""Bound the upper ends of the unrestricted distance-ladder infima."""
import json
import math
from fractions import Fraction as F
import numpy as np
from scipy.linalg import cholesky
import admit
from likelihood import HERE, dump, pantheon_raw, load_bao

S=10**8
ETA=F(1,2000)

def exact_covariance(mask):
    """Return twice the symmetric covariance in units of the printed decimal."""
    with (admit.DATA/'pantheon_plus_cov.txt').open() as f:
        n=int(f.readline())
        raw=np.fromiter((admit.cov_integer(s) for s in f),dtype=np.int64,count=n*n).reshape(n,n)
    ci=raw[np.ix_(mask,mask)]
    return ci+ci.T


def eigen_floor():
    """Prove C >= eta I - ||R||_infinity I with an integer Gram matrix."""
    t,c=pantheon_raw()
    mask=(t['zHD']>.01)|(t['IS_CALIBRATOR']==1)
    c=c[np.ix_(mask,mask)]
    # The covariance used by the fit is the average of the two printed triangles.
    cs=exact_covariance(mask)*(S//2)
    l=np.rint(cholesky(c-float(ETA)*np.eye(len(c)),lower=True)*S).astype('int64')
    # The simple worst-case product bound also prevents overflow in partial sums.
    if len(c)*int(abs(l).max())**2>=2**63: raise ValueError('Gram overflow bound failed.')
    # Integer dot products make the matrix proof independent of the proposed factor.
    gram=np.einsum('ik,jk->ij',l,l,optimize=False)
    r=cs-gram
    r.flat[::len(r)+1]-=int(ETA*S*S)
    if int(np.abs(r).max())*len(c)>=2**63:raise ValueError('Row sum overflow bound failed.')
    radius=int(np.max(np.abs(r).sum(axis=1)))
    eta=ETA-F(radius,S*S)
    if eta<=0:raise ValueError('The covariance is not certified positive definite.')
    return eta,radius


def forward_distance(t,m,rd):
    """Invert the magnitude law with rational bisection and a bounded logarithm."""
    target=t-m-25
    low,high=F(1,100),F(100)
    if not admit.mag(rd*low)[1]<=target<=admit.mag(rd*high)[0]:
        raise ValueError('The initial BAO distance interval does not enclose the prediction.')
    for _ in range(64):
        mid=(low+high)/2
        a,b=admit.mag(rd*mid)
        if b<target:low=mid
        elif a>target:high=mid
        else:break
    return low,high


def bound(eta):
    raw=admit.table()
    selected=[bool(c or z>F('.01')) for c,z,_,_,_ in raw]
    idx=np.where(selected)[0]
    # Reconstruct exact C entries on 2*10^8 from the verified printed format.
    ci=exact_covariance(idx)
    sn=[r for r,use in zip(raw,selected) if use]
    weights=json.loads((HERE/'dual_weights.json').read_text())
    fits=json.loads((HERE/'order_fits.json').read_text())
    bao=admit.bao()
    zb,k,obs,cov=load_bao()
    out={}
    for kind,row in fits.items():
        ln=10**10
        nodes=[(F(str(z)),F(round(v*ln),ln)) for z,v in zip(row['z'],row['t'])]
        if any(b[1]<a[1] for a,b in zip(nodes,nodes[1:])):raise ValueError('Unordered primal nodes.')
        nodes=dict(nodes);m=F(round(row['M_B']*ln),ln)
        rd=F(round(row.get('rd',145)*ln),ln)
        if rd<=0 or (kind=='fixed' and rd<145):raise ValueError('Invalid sound horizon in the example.')
        ws=weights[kind]['sn'];den=weights[kind]['denominator']
        # Integer row products use arbitrary-precision sums.
        cw=[F(sum(a*b for a,b in zip(rowi.tolist(),ws)),2*S*den) for rowi in ci]
        correction=F();vg=F()
        for wi,(cal,z,hel,mag,cep),vi in zip(ws,sn,cw):
            e=((mag-cep-m,)*2 if cal else admit.add((mag-nodes[z],)*2,admit.scale(admit.mag(1+hel),-1)))
            # Cauchy's bound on the remaining error uses the certified eigenvalue floor.
            correction+=admit.square((e[0]-vi,e[1]-vi))[1]
            vg+=admit.scale((2*e[0]-vi,2*e[1]-vi),F(wi,den))[1]
        upper_sn=vg+correction/eta
        upper_bao=F()
        if kind!='sn':
            for z,y,v in bao:
                a,b=forward_distance(nodes[z],m,rd)
                upper_bao+=admit.square((a-y,b-y))[1]/v
            keep=k=='DM'
            # Conditional optimum for the remaining seven BAO entries.
            # The covariance contains separate 2x2 blocks. Verify their structure.
            cc=[[F(v) for v in line.split()] for line in (admit.DATA/'cov.txt').read_text().splitlines()
                if line.strip() and not line.startswith('#')]
            rr=[line.split() for line in (admit.DATA/'mean.txt').read_text().splitlines()
                if line.strip() and not line.startswith('#')]
            dmidx=np.flatnonzero(keep)
            for j in np.flatnonzero(~keep):
                target=F(rr[j][1])
                for i,(z,y,v) in zip(dmidx,bao):
                    a,b=forward_distance(nodes[z],m,rd) if cc[j][i] else (y,y)
                    target+=admit.scale((a-y,b-y),cc[j][i]/v)[0]
                if target<=0:raise ValueError('A required radial distance is nonpositive.')
        upper=F(math.ceil((upper_sn+upper_bao)*10**7),10**7)
        out[kind]={'upper_chi2':float(upper),'upper_rational':[str(upper.numerator),str(upper.denominator)],
                   'cov_eigen_floor':float(eta),'rd':float(rd),'M_B':float(m)}
    return out


if __name__=='__main__':
    for name,sha in admit.HASH.items():admit.check(admit.digest(admit.DATA/name)==sha,'Input hash mismatch.')
    eta,r=eigen_floor()
    out=bound(eta)
    dump('primal_bounds.json',dict(cov_eigenvalue_lower=[str(eta.numerator),str(eta.denominator)],
                                  gram_row_sum_integer=r,chi2=out))
    print('Covariance eigenvalue lower bound',float(eta))
    for k,row in out.items():print(k,row['upper_chi2'])
