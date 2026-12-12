"""Floating-point diagnostics and independent reconstructions of both transformed planes."""
from grids import *
import csv,gzip,io
pairs=[('M2','M1'),('M2','COSI'),('M1','COSI'),('DIST','M1'),('DIST','M2'),('DIST','COSI')]
def describe(d,m):
    out={}
    for k,v in d.items():
        if not isinstance(v,np.ndarray):
            out[k]=v
            continue
        assert np.isfinite(v).all() and v.min()>=0
        rec=dict(shape=list(v.shape),min=v.min(),max=v.max(),sum=v.sum(),nonzero=int((v>0).sum()))
        if not k.startswith('pdf'):
            delta=np.diff(v)
            assert delta.min()>0
            rec.update(min_step=delta.min(),max_step=delta.max(),nominal=(v[-1]-v[0])/499,
                linspace_error=abs(v-np.linspace(v[0],v[-1],500)).max())
        if k.startswith('pdf_'):
            key=k[4:];markers=d['credible_interval_'+key]
            rec['marker_cdf']=[norm(v)[d[key]<=t].sum() for t in markers]
        out[k]=rec
    for r,c in pairs:
        k='pdf2D_'+r+c;T=d[k]
        out[k].update(row=r,column=c,storage='F' if T.flags.f_contiguous else 'C',
                    marginal_tv={r:tv(T.sum(1),d['pdf_'+r]),c:tv(T.sum(0),d['pdf_'+c])},
                    step_area_sum=T.sum()*(d[r][1]-d[r][0])*(d[c][1]-d[c][0]))
    return out
def project(d,model,writer):
    c,x,y,A,B,H,f=[d[v] for v in ['COSI','M1','M2','pdf2D_M2COSI','pdf2D_M2M1','pdf2D_M1COSI','massfunc']]
    y=y[:,None]
    u=y**1.5*(1-c*c)**.75/np.sqrt(f)
    mass=u-y
    J=2*(1-c*c)/(3*c*u)
    Jy=2*y/(3*u-2*y)
    j=np.searchsorted((x[1:]+x[:-1])/2,mass)
    idx=j+np.arange(500)[:,None]*500
    idx2=j*500+np.arange(500)
    def agg(w,k=idx):
        return np.bincount(k.ravel(),weights=w.ravel(),minlength=250000).reshape(500,500)
    n=agg(np.ones_like(A)); m=agg(np.ones_like(A),idx2)
    T=agg(A*J)/np.maximum(n,1)
    V=agg(A*Jy,idx2)/np.maximum(m,1)
    def drop(t):
        v=t.copy()
        v[np.arange(500),499-(v[:,::-1]>0).argmax(1)]=0
        return v
    clipped=drop(T)
    assert np.array_equal(clipped>0,B>0) and np.array_equal(drop(V.T).T>0,H>0)
    assert tv(clipped,B)<1e-12 and tv(drop(V.T).T,H)<1e-12
    # A density sampled at the inverse image of each central mass.
    z=1-f**(2/3)*(x+y)**(4/3)/y**2
    C=np.sqrt(np.maximum(z,0))
    jac=2*(1-C*C)/(3*np.maximum(C,1e-8)*(x+y))
    lin=np.array([np.interp(w,c,row,left=0,right=0) for row,w in zip(A,C)])
    alt=np.array([np.interp(w,c,row,left=0,right=0) for row,w in zip(H,C.T)]).T
    # At fixed M1, |dc/dy| = (1-c^2)(3 M1 + y)/(3 c y (M1+y)).
    viaH=alt*jac*(3*x+y)/(2*y)
    source=agg(A)
    candidates={'node_transport':source,'center_linear_J':lin*jac,'via_M1COSI':viaH}
    for label,G in [('identity',1),('J',J),('inverse',1/J),('J_twice',J**2),('Jy',Jy),('J_Jy',J*Jy),('J_over_Jy',J/Jy)]:
        val=agg(A*G)
        for mode,t in [('sum',val),('mean',val/np.maximum(n,1))]:
            candidates[label+'_'+mode]=t
            candidates[label+'_'+mode+'_drop']=drop(t)
    results={k:dict(tv=tv(t,B),mask_errors=int(np.count_nonzero((t>0)!=(B>0))),
                     peak_abs=abs(norm(t)-norm(B)).max()) for k,t in candidates.items()}
    nb,nc,nt=map(norm,(B,clipped,T))
    for i,k in np.argwhere(T>0):
        writer.writerow([model,i,k,int(n[i,k]),nb[i,k],nt[i,k],nc[i,k],nb[i,k]-nc[i,k],
                         nb[i,k]/nt[i,k],nb[i,k]/nc[i,k] if nc[i,k] else ''])
    print(model,results['J_mean_drop'],tv(drop(V.T).T,H))
    return dict(tests=results,M1COSI_tv=tv(drop(V.T).T,H),
        support_hist=np.bincount((B>0).sum(1)).tolist(),
        retained_median_ratio=float(np.median(nb[B>0]/nt[B>0])),
        retained_count_relative_error_over_one_percent=int((abs(nb[nb>0]/nc[nb>0]-1)>.01).sum())),dict(
        sum_nodes=norm(source),mean_J=nt,mean_J_drop=nc,mean_Jy_drop=norm(drop(V.T).T))
def run():
    D={k:load(k) for k in FILES}
    summary={k:describe(d,k) for k,d in D.items()}
    ds=list(D.values())[1:];avg=D['ModelAveraged']
    for k,v in avg.items():
        if not isinstance(v,np.ndarray):continue
        if not k.startswith('pdf'):assert all(np.array_equal(d[k],v) for d in ds)
        else:
            expected=sum(norm(d[k]) for d in ds)
            summary['ModelAveraged'][k]['mixture_tv']=tv(v,expected)
    save('inventory',dict(attribution=ATTR,archives=summary))
    cases={}; alternatives=[]
    with open(ART/'residuals.csv.gz','wb') as file,gzip.GzipFile(fileobj=file,mode='wb',mtime=0) as z,io.TextIOWrapper(z,encoding='utf-8') as buf:
        w=csv.writer(buf)
        w.writerow('model M2_index M1_index count released full clipped residual ratio_full ratio_clipped'.split())
        for k,d in list(D.items())[1:]:
            cases[k],grids=project(d,k,w)
            alternatives.append(grids)
    summary={}
    for k in alternatives[0]:
        t=sum(r[k] for r in alternatives)/3
        a=t.sum(1) if k=='mean_Jy_drop' else t.sum(0)
        summary[k]=dict(tail=a[avg['M1']>=2.08].sum(),tv_M1=tv(a,avg['pdf_M1']),
                        tv_M2=tv(t.sum(1),avg['pdf_M2']) if k!='mean_Jy_drop' else None)
    print(summary)
    save('alternatives',dict(attribution=ATTR,models=cases,mixtures=summary))
if __name__=='__main__':run()
