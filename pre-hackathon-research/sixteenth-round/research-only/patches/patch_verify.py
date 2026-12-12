"""Check uniqueness of the three deletions when a finite source patch is dark."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from nominal import *
import heapq,gzip
if not __debug__:raise RuntimeError('Enable assertions.')
HERE=Path(__file__).resolve().parent
WEIGHT=10**14
BIG=list(map(max,B,ZONE))
def lower_signal(w,limits):
    return signal(w,WEIGHT,limits)

def check_projection(w,means):
    Fg=means.reshape(171**2,26,2).astype(object)
    y,x=np.mgrid[-85:86,-85:86]
    inner=y*y+x*x<=2500
    patch=set();entries=[]
    for kernel in J:
        Z=C['scatter'](w,offsets,kernel)
        norm=sum(kernel.flat)
        assert sum(Z.flat)==norm*sum(w)
        den=norm*WEIGHT
        a=Z.ravel()
        top=np.maximum(a,0)@Fg[:,:,1]+np.minimum(a,0)@Fg[:,:,0]
        assert max(top)<=0
        pos=(Z>0)&inner
        patch.update(zip(y[pos].tolist(),x[pos].tolist()))
        assert np.any(pos)
        peak=F(sum(Z[pos]),den);total=F(max(Z[pos]),den)
        outer=F(sum(Z[(Z>0)&~inner]),den)
        entries.append([peak,total,outer,hi(F(max(top),den*T))])
    assert entries[1][2]==0
    return patch,entries

def price(w,means):
    patch,entries=check_projection(w,means)
    a,b=entries
    d=max(a[0],b[0]);t=max(a[1],b[1]);o=a[2]
    summary=dict(support=sum(x!=0 for x in w),inner_sites=len(patch),
                 outer_charge_upper=hi(100000*o),projection_upper=[a[-1],b[-1]])
    for key,lim in [('nominal',B),('larger',BIG),('zone',ZONE)]:
        A=lower_signal(w,lim)
        slack=A-100000*o
        summary[key]=dict(reserve_lower=lo(slack),peak_lower=lo(slack/d),
                  sum_lower=lo(slack/t),additive_lower=lo(slack*WEIGHT/sum(map(abs,w))),
                  outer_cap_open=int(A/o) if o and A/o!=int(A/o) else int(A/o)-1 if o else None,
                  clipped_reserve_lower=lo(A),clipped_peak_lower=lo(A/b[0]),clipped_sum_lower=lo(A/b[1]))
    return patch,summary

def prove_coverage(family,limit):
    masks={}
    for j,controls in enumerate(family):
        for i in controls:masks[i]=masks.get(i,0)|(1<<j)
    patterns=set(masks.values())
    reachable={0}
    for _ in range(limit):
        reachable|={a|b for a in reachable for b in patterns}
    assert (1<<len(family))-1 not in reachable
    return dict(available_controls=len(masks),patterns=len(patterns),
        max_losses=limit,maximum_tests_hit=max(x.bit_count() for x in reachable))

def area_geometry(cells,steps=512):
    # Bound the lens Jacobian on each detector pixel. The interval library
    # encloses the core radius at the center of each adaptive square.
    assert F('.1798')**2+F('.02095511620674982')**2<F('.182')**2
    M=L['constants']();Q=L['Q'];point=L['point']
    heap=[];ticks=0
    def push(y,x,side,lip):
        nonlocal ticks
        by,bx,r=L['ray'](point(y),point(x),M)
        pad=ceil(F('.002')*(F('1.05')*Q+r))+ceil(lip*side*F('1.415')*Q/2)
        radius=(by.square()+bx.square()).root().h+pad
        heapq.heappush(heap,(-radius,ticks,y,x,side,lip))
        ticks+=1
    for i,j in sorted(cells):
        y=F('.06')*i+F('.0320002439118')
        x=F('.06')*j+F('.01593327260276')
        ax=max(F(0),abs(x-F('.080'))-F('.03'))
        ay=max(F(0),abs(y+F('.029'))-F('.03'))
        r=max(ax,ay)
        assert r>F('.034')
        p=2*F('.40556')/(F('1.558')*r)
        if ax:p=min(p,2*F('.40556')*F('.592')/(F('1.558')*ax))
        assert p*F('1e-8')/(F('.558')*r)**2<F('.001')
        lip=max(F('1.19'),p-F('.81'))
        push(y,x,F('.06'),lip)
    for _ in range(steps):
        _,_,y,x,s,lip=heapq.heappop(heap)
        for dy in (-1,1):
            for dx in (-1,1):push(y+dy*s/4,x+dx*s/4,s/2,lip)
    return dict(subdivisions=steps,final_squares=len(heap),radius_millionths=ceil(F(-heap[0][0]*10**6,Q)))

def verify_profile(family,means,rule):
    assert rule in ('nominal','larger','zone')
    union=set();proof=[];relevant=[]
    for j,p in enumerate(PI):
        tests=[];controls=[]
        for row in family[j]:
            w=L['sparse'](row,len(V))
            assert w[p]==WEIGHT and sum(w)<=0
            assert [i for i,z in enumerate(w) if z>0]==[p]
            indices={i for i,z in enumerate(w) if z<0}
            assert not indices.intersection(PI)
            patch,trial=price(w,means)
            assert trial[rule]['reserve_lower']>0
            print('test',j,len(tests),len(patch),trial[rule]['reserve_lower'],flush=True)
            union.update(patch);controls.append(indices);tests.append(trial);relevant.append(trial[rule])
        proof.append(dict(target=offsets[p],coverage=prove_coverage(controls,3-j),tests=tests))
    return dict(rule=rule,sites=sorted(map(list,union)),tests=proof,
        summary={k:min(r[k] for r in relevant if r[k] is not None) for k in relevant[0]},
        geometry=area_geometry(union))
def run(path,fast=False):
    means=get_means(fast)
    archive=LAB/'ninth-round/records/corruption.json'
    digest=sha256(means.astype('>i8').tobytes()).hexdigest()
    assert digest==json.loads(archive.read_text())['mean_field_sha256']
    with gzip.open(path,'rt')as f:rec=json.load(f)
    assert rec['denominator']==WEIGHT
    out=dict(denominator=SCALE,digest=L['digest'](path),inputs=hashes,means=digest,
             result=verify_profile(rec['family'],means,rec['rule']))
    print(path,len(out['result']['sites']),out['result']['summary'],out['result']['geometry'],flush=True)
    target=Path(path).with_suffix('').with_suffix('.checked.json')
    text=json.dumps(out,indent=2,sort_keys=True)+'\n'
    if target.exists():assert target.read_text()==text
    else:target.write_text(text)
if __name__=='__main__':
    for path in sys.argv[1:]:
        if path!='--fast':run(Path(path),'--fast' in sys.argv)
