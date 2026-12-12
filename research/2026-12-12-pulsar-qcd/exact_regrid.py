"""Certify two regridding rules with integer fourth roots and exact normalization bounds."""
from timing import *
from math import isqrt
import hashlib
R=1<<100
S=1<<180
def fixed(a):
    den,z=integer(a)
    assert R%den==0
    return [u*(R//den) for u in z]
def audit(d):
    X,Y,C=map(fixed,(d['M1'],d['M2'],d['COSI']))
    f=fixed([d['massfunc']])[0]
    edges=[(a+b)//2 for a,b in zip(X,X[1:])]
    assert all((a+b)%2==0 for a,b in zip(X,X[1:]))
    a=d['pdf2D_M2COSI']
    den,A=integer(a.ravel())
    # u = M1 + M2. The exact root lies in [k,k+1) in R units.
    # u^4 = y^6 (1-c^2)^3 / f^2.
    hh=[R*R-c*c for c in C]
    cubes=[h**3 for h in hh]
    den4=R**6*f*f
    results=[]
    for _ in range(2):
        results.append(([0]*250000,[0]*250000,[0]*250000,[-1]*500))
    assignment=hashlib.sha256()
    for i,y in enumerate(Y):
        y6=y**6
        for l,c in enumerate(C):
            k=isqrt(isqrt(y6*cubes[l]//den4))
            j=bisect_right(edges,k-y)
            assert 0<j<499 and edges[j-1]<k-y and k+1-y<edges[j]
            assignment.update(j.to_bytes(2,'big'))
            w=A[i*500+l]
            for (n,lo,hi,last),num,b0,b1,s,t in (
                    (results[0],2*hh[l],3*c*k,3*c*(k+1),i,i*500+j),
                    (results[1],2*y,3*k-2*y,3*(k+1)-2*y,l,j*500+l)):
                n[t]+=1
                if w:
                    last[s]=max(last[s],j)
                    lo[t]+=w*(R*num//b1)
                    hi[t]+=w*(-(-R*num//b0))
    out={}
    for q,(n,L,H,last) in enumerate(results):
        name=['pdf2D_M2M1','pdf2D_M1COSI'][q]
        # Scale each mean by the same positive factor.
        for t in range(len(n)):
            if n[t]:
                L[t]=L[t]//n[t]
                H[t]=-(-H[t]//n[t])
        fullL,fullH=sum(L),sum(H)
        assert last.count(-1)==2
        for s,j in enumerate(last):
            if j>=0:
                t=(s*500+j if q==0 else 500*j+s)
                assert L[t]>0
                L[t]=H[t]=0
        tl,th=sum(L),sum(H)
        _,v=integer(d[name].ravel()); total=sum(v)
        assert all((x>0)==(z>0)==(y>0) for x,y,z in zip(L,H,v))
        # Absolute errors in units of S. Test every coordinate.
        upper=peak=0
        for x,y,z in zip(L,H,v):
            if z:
                nmax=max(z*th*tl-x*total*tl,y*total*th-z*th*tl)
                err=-(-nmax*S//(total*tl*th))
                peak=max(peak,err);upper+=err
        assert upper*10**12<2*S
        out[name]=dict(removed_1e12=[bounds(F(fullL-th,fullL))[0],bounds(F(fullH-tl,fullH))[1]],
            positive=sum(x>0 for x in L),support_errors=0,removed_bins=498,
            TV_upper_1e18=-(-upper*10**18//(2*S)),peak_abs_upper_1e18=-(-peak*10**18//S))
    return dict(assignment_sha256=assignment.hexdigest(),**out)
def main():
    ans={}; models=list(FILES)
    for m in models[1:]:
        ans[m]=audit(load(m))
        print(m,ans[m],flush=True)
    for field in ['pdf2D_M2M1','pdf2D_M1COSI']:
        V=[integer(load(m)[field].ravel())[1] for m in models]
        den=lcm(*(sum(v) for v in V))
        coeff=[(3 if i==0 else -1)*(den//sum(v)) for i,v in enumerate(V)]
        diff=[abs(sum(x*y for x,y in zip(col,coeff))) for col in zip(*V)]
        a=bounds(F(sum(diff),6*den),10**18)[1]
        b=bounds(F(max(diff),3*den),10**18)[1]
        ans.setdefault(models[0],{})[field]=dict(mixture_TV_upper_1e18=a,
            TV_upper_1e18=a+max(ans[m][field]['TV_upper_1e18'] for m in models[1:]),
            peak_abs_upper_1e18=b+max(ans[m][field]['peak_abs_upper_1e18'] for m in models[1:]),
            support_errors=sum((x>0)!=any(y>0 for y in rest) for x,*rest in zip(*V)))
        assert ans[models[0]][field]['TV_upper_1e18']<10**6
    print(ans[models[0]])
    save('regrid-proof',dict(attribution=ATTR,hashes=FILES,root_scale=R,error_scale=S,models=ans))
if __name__=='__main__':main()
