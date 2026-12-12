"""Check the intersection of the two sets of direct error limits."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from nominal import *
from itertools import combinations
if not __debug__:raise RuntimeError('Enable assertions.')
HERE=Path(__file__).resolve().parent
SMALL=list(map(min,B,ZONE))
def test(means,rows):
    weights=L['sparse'](rows,len(V))
    support={i for i,w in enumerate(weights) if w}
    g=signal(weights,SCALE,SMALL)
    assert g>0
    peaks=[]
    for kernel in J:
        z=C['scatter'](weights,offsets,kernel)
        assert sum(z.flat)==sum(kernel.flat)*sum(weights)
        v=z.ravel();idx=np.flatnonzero(v)
        f=means.reshape(171*171,26,2)[idx].astype(object)
        result=np.maximum(v[idx],0)@f[:,:,1]+np.minimum(v[idx],0)@f[:,:,0]
        peaks.append(hi(F(max(result),SCALE*T*sum(kernel.flat))))
    assert max(peaks)<0
    return dict(gap_lower=lo(g),maximum_fg_upper=peaks,
                additive_lower=lo(g*SCALE/sum(map(abs,weights)))),support
def lower(means,rec):
    first=[]
    for j,p in enumerate(PI):
        family=[q for q in rec['primary'] if q['p']==p]
        assert len(family)==6-j
        seen=set(PI)-{p}
        for q in family:
            r,active=test(means,q['w'])
            assert p in active and not (active&seen)
            seen.update(active-{p});first.append(r)
        print('required',offsets[p],len(family),flush=True)
    second=[];edges=[]
    for q in rec['proofs']:
        r,active=test(means,q)
        assert not active.intersection(PI)
        edges.append(active);second.append(r)
    assert edges
    assert not set.intersection(*edges)
    available=set.union(*edges)
    hits=[tuple(t) for t in combinations(sorted(available),2) if all(set(t)&a for a in edges)]
    assert len(hits)==1 and [list(hits[0])]==[v['extra'] for v in rec['examples']]
    print('only extra pair',[(j,offsets[j])for j in hits[0]],'union',len(available),flush=True)
    return dict(primary=first,extra=second,extra_union_size=len(available),pair=list(hits[0]))
def upper(means,rec):
    example,=rec['examples'];extra=example['extra'];dropped=set(PI+extra)
    assert len(dropped)==5
    scenes=example['scenes']
    assert [x[-1]for x in scenes]==[-1500000,1500000]
    res=[]
    U=C['S'];Q=C['J'];factor=D*(T//U)
    for x in scenes:
        assert len(x)==14 and all(type(z)==int for z in x) and min(x[:-1])>=0 and sum(x[:-1])<=32*D
        assert T%U==0 and sum(x[:-1])*T+factor<2**63
        field=np.einsum('ijmkl,m->ijkl',means,np.array(x[:-1],dtype=np.int64),dtype=np.int64,optimize=False)
        field[:,:,:,0]//=factor
        field[:,:,:,1]=(field[:,:,:,1]+factor-1)//factor
        sky=F(x[-1],D)
        cases=[]
        for j,kernel in enumerate(J):
            for mode in range(2):
                low,high=C['predict'](field[:,:,mode,:],kernel)
                damaged=[];ratio=[];slack=[]
                for k,(row,col) in enumerate(offsets):
                    a=F(int(low[row+50,col+50]),U*Q)+sky-V[k]
                    b=F(int(high[row+50,col+50]),U*Q)+sky-V[k]
                    if k in dropped:
                        damaged.append(max(a,-b)/SMALL[k])
                    else:
                        ratio.append((max(-a,b)/SMALL[k],k))
                        slack.append(SMALL[k]-max(-a,b))
                assert len(ratio)==6675 and min(damaged)>1 and min(slack)>0
                r,k=max(ratio)
                cases.append(dict(kernel=j,mode=mode,ratio_upper=hi(r),worst=offsets[k],
                                  margin_lower=lo(min(slack)),miss_lower=lo(min(damaged))))
                print('fit',sky,j,mode,hi(r),lo(min(slack)),flush=True)
        res.append(dict(foreground_plus_sky=x,height_upper=hi(F(int(field.max()),U)),checks=cases))
    return dict(deleted=[offsets[i]for i in PI+extra],cases=res)
def run(fast=False):
    means=get_means(fast)
    digest=sha256(means.astype('>i8').tobytes()).hexdigest()
    assert digest==json.loads((LAB/'ninth-round/records/corruption.json').read_text())['mean_field_sha256']
    path=HERE/'minimum.json'
    rec=json.loads(path.read_text())
    return dict(denominator=SCALE,scene_denominator=D,inputs=hashes,field_digest=digest,
        witness_digest=L['digest'](path),lower=lower(means,rec),upper=upper(means,rec))
if __name__=='__main__':
    text=json.dumps(run('--fast' in sys.argv),indent=2,sort_keys=True)+'\n'
    dest=HERE/'minimum-checked.json'
    if dest.exists():assert dest.read_text()==text
    else:dest.write_text(text)
