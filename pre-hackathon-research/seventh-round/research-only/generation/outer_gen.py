exec(open('mass_general.py').read().rsplit("if __name__=='__main__':",1)[0])
import json
def mass_cover(c,N=100,k=24,verbose=False):
    out=[]
    def rec(a,b):
        def row(m,u):
            it,why,got=mass_check(c,a,b,m,u,N=N,times=k)
            if not it:return None
            return [str(m),str(u) if u else None,it,why,str(got)]
        steps=[]
        m=c.L
        whole=row(m,None)
        if not whole and b-a>S//100:
            mid=(a+b)//2;rec(a,mid);rec(mid,b);return
        while not whole:
            ok=False
            for width in ['.25','.125','.0625','.03125']:
                upper=m+Q(width)
                ans=row(m,upper)
                if ans:
                    steps.append(ans)
                    m=upper
                    ok=True
                    break
            if not ok:
                if b-a<S//10000:
                    raise ValueError(('mass',a/S,b/S,float(m),mass_check(c,a,b,m,m+Q('.01'),N=N,times=k)))
                mid=(a+b)//2;rec(a,mid);rec(mid,b);return
            whole=row(m,None)
            assert m<7
        steps.append(whole)
        out.append([str(a),str(b),steps])
        if verbose:print('low',a/S,b/S,len(steps),flush=True)
    for i,j in [(0,5),(5,10),(10,13),(13,15),(15,20),(20,25),(25,30)]:
        rec(i*S//100,j*S//100)
    return out

def core_cover(c,verbose=False):
    out=[]
    def rec(a,b):
        ans,d,x=c.high(a,b,it=72)
        if ans is not None:
            out.append([str(a),str(b),ans,str(d),str(x)])
            if verbose and len(out)%20==0:print('high',len(out),a/S,flush=True)
            return
        if b-a<S//10**7:
            raise ValueError(('core',a/S,b/S,d/S))
        mid=(a+b)//2
        rec(a,mid);rec(mid,b)
    rec(c.goal,S//2)
    return out

def build(tag,args):
    c=Star(**args)
    st=time.time()
    low=mass_cover(c,N=100,k=20,verbose=True)
    print(tag,'low',len(low),sum(len(r[2]) for r in low),time.time()-st,flush=True)
    h=sum(z[3] for z in c.slabs)
    bridge=(Q(1)-Q(2,5)/(1-Q(h,16*S))**64)/2
    assert dn(bridge)>c.goal
    high=core_cover(c,True)
    out=dict(params=args,mass_cells=100,total=low,core=high,H=str(h),bridge=str(dn(bridge)),pressure=str(c.ph),energy=str(c.eh))
    print(tag,'done',len(high),time.time()-st,flush=True)
    Path('unknown_'+tag+'.json').write_text(json.dumps(out,indent=1)+'\n')
configs={
 'A':dict(t='1.7',end='1.8',m='2.075',goal='.11'),
 'B':dict(t='1.8',end='2',m='2.075',goal='.13'),
 'C':dict(t='1.95',end='2',m='1.995',goal='.13')}
if __name__=='__main__':
    for key,params in configs.items():
        try:build(key,params)
        except ValueError as err:print(key,err,flush=True)
