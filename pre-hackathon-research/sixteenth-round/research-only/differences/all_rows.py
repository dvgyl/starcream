"""Verify all direct rows and their shared differences."""
import sys,gzip,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import nominal as n
import envelope as p
from inputs import *
from math import floor,ceil
if not __debug__:raise RuntimeError('Enable assertions.')
HERE=Path(__file__).resolve().parent
D=10**12
R0,S0=p.adopted()
m=len(V)

def dark_cases(means,x):
    unit=C['S']
    assert T%unit==0
    scale=n.D*(T//unit)
    assert len(x)==14 and min(x[:-1])>=0 and sum(x[:-1])<=32*n.D
    assert sum(x[:-1])*T+scale<2**63 and np.max(means)<=T and np.min(means)>=0
    values=np.einsum('ijmkl,m->ijkl',means,np.array(x[:-1],dtype=np.int64),dtype=np.int64,optimize=False)
    values[:,:,:,0]//=scale
    values[:,:,:,1]=(values[:,:,:,1]+scale-1)//scale
    for kernel in J:
        for mode in range(2):
            bottom,top=C['predict'](values[:,:,mode,:],kernel)
            lo=[F(int(bottom[i+50,j+50]),unit*C['J']) for i,j in offsets]
            hi=[F(int(top[i+50,j+50]),unit*C['J']) for i,j in offsets]
            yield lo,hi,F(x[-1],n.D)

def residual(cases):
    direct={}; edges={}
    for lo,hi,sky in cases:
        assert len(lo)==m==len(hi)
        for i in range(m):
            a,b=V[i]-hi[i]-sky,V[i]-lo[i]-sky
            assert a<=b
            c,d=direct.get(i,(a,b))
            direct[i]=(min(c,a),max(d,b))
        for j,(i,k) in enumerate(pairs):
            a=V[i]-V[k]-hi[i]+lo[k]
            b=V[i]-V[k]-lo[i]+hi[k]
            c,d=edges.get(j,(a,b))
            edges[j]=(min(c,a),max(d,b))
    assert len(direct)==m and len(edges)==8
    return direct,edges


def direct_floor(data,omit):
    direct,_=data
    best=F(0); index=None
    for i,(a,b) in direct.items():
        if i in omit:continue
        w=max(max(b,-a)/(R0[i]+S0[i]),(b-a)/(2*R0[i]))
        if w>best:best=w;index=i
    return best,index

def graph(data,omit):
    _,edges=data
    adj={}
    for j,(i,k) in enumerate(pairs):
        if i in omit or k in omit:continue
        a,b=edges[j]
        adj.setdefault(k,[]).append((i,b,R0[m+j]))
        adj.setdefault(i,[]).append((k,-a,R0[m+j]))
    return adj

def direct_range(i,direct,t):
    a,b=direct[i]
    return max(-S0[i]*t,b-R0[i]*t),min(S0[i]*t,a+R0[i]*t)

def pair_floor(data,adj,t):
    direct,_=data
    ranges={i:direct_range(i,direct,t) for i in adj}
    q=F(0); qpath=[]
    for start in adj:
        def visit(path,y,r):
            nonlocal q,qpath
            site=path[-1]
            if r:
                v=ranges[start][0]+y-ranges[site][1]
                if q*r<v:q=v/r; qpath=path
            for i,delta,cap in adj[site]:
                if i==path[0]:
                    if y+delta>q*(r+cap):q=(y+delta)/(r+cap);qpath=path+[i]
                elif i not in path:visit(path+[i],y+delta,r+cap)
        visit([start],F(0),F(0))
    return q,qpath

def choose_shifts(data,adj,omit,t,q):
    direct,_=data
    h=[F(0)]*m
    for i in range(m):
        if i in omit:continue
        a,b=direct_range(i,direct,t)
        assert a<=b
        h[i]=a if i in adj else (a+b)/2
    for _ in range(len(adj)):
        for k in adj:
            for i,delta,cap in adj[k]:
                h[i]=max(h[i],h[k]+delta-q*cap)
    return h

def verify(data,omit,h,t,q):
    direct,edges=data
    assert len(h)==len(V) and all(h[i]==0 for i in omit)
    groups=[[],[],[]]
    zone=F(0)
    for i,(a,b) in direct.items():
        if i in omit:continue
        stat=max(h[i]-a,b-h[i])
        groups[0].append((stat,R0[i],i))
        groups[1].append((abs(h[i]),S0[i],i))
        zone=max(zone,max(-a,b)/n.ZONE[i])
    for j,(i,k) in enumerate(pairs):
        if i in omit or k in omit:continue
        a,b=edges[j]
        z=h[i]-h[k]
        groups[2].append((max(z-a,b-z),R0[m+j],j))
    info={}
    for label,group,ratio in zip(('direct','systematic','difference'),groups,(t,t,q),strict=True):
        actual,id0=max((x/y,i) for x,y,i in group)
        reserve=min(y-x for x,y,i in group)
        assert actual<=ratio
        info[label]=dict(count=len(group),worst=id0,ratio_upper=n.hi(actual),slack_lower=n.lo(reserve))
    info['two_zone_ratio_upper']=n.hi(zone)
    return info

def report(name,data,omit,storage,with_zone):
    u,i=direct_floor(data,omit)
    adj=graph(data,omit)
    assert u<1
    out=dict(omitted=sorted(omit),direct_index=i,direct_offset=offsets[i],
             direct_floor=[n.lo(u),n.hi(u)],runs=[])
    for k,t in enumerate((u,F(1))):
        q,path=pair_floor(data,adj,t)
        assert q<=t
        h=choose_shifts(data,adj,omit,t,q)
        exact=verify(data,omit,h,t,q)
        assert not with_zone or exact['two_zone_ratio_upper']<D
        den=10**12
        if k==1:
            near=F('0.99999999')
            assert near>u
            q1,_=pair_floor(data,adj,near)
            h=choose_shifts(data,adj,omit,near,q1)
        integers=[round(z*den) for z in h]
        actual=verify(data,omit,[F(z,den) for z in integers],F(1),F(1))
        assert all(actual[g]['slack_lower']>0 for g in ('direct','systematic','difference'))
        key=name+('_balanced' if k==0 else '_tight_difference')
        storage[key]=integers
        print(key,'t',n.hi(t),'q',n.hi(q),path,'rounded',
              [actual[g]['ratio_upper'] for g in ('direct','systematic','difference')],
              'zone',exact['two_zone_ratio_upper'],flush=True)
        out['runs'].append(dict(key=key,direct_factor=[n.lo(t),n.hi(t)],difference_floor=[n.lo(q),n.hi(q)],
            path_indices=path,path_offsets=[offsets[j] for j in path],exact=exact,rounded=actual))
    return out

def run(fast):
    storage={};profiles={}
    assert len(V)==6680 and len(pairs)==8 and len(R0)==6688 and len(S0)==6680
    assert min(R0)>0 and min(S0)>0 and [x[-1] for x in n.SCENES]==[-1500000,1500000]
    assert [i for i,(j,k) in enumerate(pairs) if {j,k}&set(n.PI)]==[3]
    with gzip.open(HERE/'mid.json.gz','rt') as f:midrows=json.load(f)
    x,height,loss,low,high=p.bounds(midrows)
    allcases=[]
    for name,scale in (('positive99',F('.99')),('positive100',F(1))):
        a=[scale*y for y in low];b=[scale*y for y in high]
        cases=[(a,b,-p.SKY),(a,b,p.SKY)]
        allcases.extend(cases)
        profiles[name]=report(name,residual(cases),set(),storage,scale<1)
    name='positive99to100'
    dd=residual(allcases)
    profiles[name]=report(name,dd,set(),storage,False)
    means=get_means(fast)
    digest=sha256(means.astype('>i8').tobytes()).hexdigest()
    assert digest=='5160adbd4b206cc579546d4e1ec8451c4bbd42c0390fb570a2520c0afe10f94a'
    example,=json.loads((HERE/'minimum.json').read_text())['examples']
    extras=example['extra']
    assert [offsets[i] for i in extras]==[[-1,-6],[1,-7]]
    for name,scenes,omit in (('zero3',n.SCENES,n.PI),('zero5',example['scenes'],n.PI+extras)):
        assert [x[-1] for x in scenes]==[-1500000,1500000]
        cases=[row for scene in scenes for row in dark_cases(means,scene)]
        profiles[name]=report(name,residual(cases),set(omit),storage,len(omit)==5)
        profiles[name]['endpoint_vectors']=scenes
    shifts=json.dumps(storage,separators=(',',':'),sort_keys=True).encode()
    store=HERE/'shifts.json.gz'
    if store.exists():assert gzip.decompress(store.read_bytes())==shifts
    else:store.write_bytes(gzip.compress(shifts,mtime=0))
    return dict(inputs=hashes,foreground_hash=digest,optics=p.DIGEST,denominator=D,shift_denominator=D,
                scene_denominator=n.D,pairs=pairs,profiles=profiles,shifts_sha256=sha256(shifts).hexdigest())
if __name__=='__main__':
    result=json.dumps(run('--fast' in sys.argv),indent=2,sort_keys=True)+'\n'
    dest=HERE/'all_rows.json'
    if dest.exists():assert dest.read_text()==result
    else:dest.write_text(result)
