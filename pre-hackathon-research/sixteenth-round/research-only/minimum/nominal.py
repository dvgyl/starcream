"""Check the number and locations of deletions for the nominal direct limits."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from inputs import *
from math import floor,ceil
if not __debug__:raise RuntimeError('Enable assertions.')
HERE=Path(__file__).resolve().parent
D=10**8
SCALE=10**12
ORIG=[(0,-6),(0,-7),(1,-6)]
PI=[offsets.index(list(o)) for o in ORIG]
ZONE=[F('.400') if i*i+j*j<=16 else F('.185') for i,j in offsets]
SCENES=[
 [1186422471,489773390,0,939047860,0,48858348,73065928,0,0,1119931,0,0,17467435,-1500000],
 [1187425902,489757840,0,938852685,0,48983264,72977897,0,0,1433987,0,0,14174723,1500000]]
def lo(x):return floor(x*SCALE)
def hi(x):return ceil(x*SCALE)
def signal(w,d,lim):
    den=sum(w)
    assert den<=0
    data=sum(a*y for a,y in zip(w,V,strict=True))
    cost=sum(abs(a)*b for a,b in zip(w,lim,strict=True))
    return (data-cost+F('.015')*den)/d

def old_tests(means,record):
    d=record['weight_denominator'];seen=set();rows=[]
    assert d>0 and len(record['projections'])==3
    for p in record['projections']:
        w=L['sparse'](p['effective_pixel_weights'],len(V))
        touched={k for k,x in enumerate(w) if x}
        assert not (touched&seen)
        seen|=touched
        pos=[k for k,a in enumerate(w) if a>0]
        assert len(pos)==1 and pos[0] in PI
        prices=[C['check_column'](w,p,d,offsets,k,means) for k in J]
        upper={k:max(a[k] for a,b in prices) for k in prices[0][0]}
        assert prices[1][0]['outer_peak']==0
        gap=signal(w,d,B)
        reserve=gap-100000*upper['outer_peak']
        maximum=signal(w,d,list(map(max,B,ZONE)))-100000*upper['outer_peak']
        assert reserve>0 and upper['patch_peak']>0 and upper['patch_sum']>0
        rows.append(dict(patch=p['patch'],positive=offsets[pos[0]],support=len(touched),
                    gap_lower=lo(gap),outer_charge_upper=hi(100000*upper['outer_peak']),
                    reserve_lower=lo(reserve),peak_lower=lo(reserve/upper['patch_peak']),
                    sum_lower=lo(reserve/upper['patch_sum']),
                    clipped_peak_lower=lo(gap/prices[1][0]['patch_peak']),
                    clipped_sum_lower=lo(gap/prices[1][0]['patch_sum']),
                    max_error_rule_reserve_lower=lo(maximum),
                    additive_lower=lo(reserve*d/sum(map(abs,w))),endpoint_checks=[b for a,b in prices]))
        print('dark patch test',rows[-1]['positive'],lo(reserve),lo(maximum),flush=True)
    return rows

def zero_unique(means,tests):
    assert len(tests)==12
    used={k:set() for k in PI}
    counts={k:0 for k in PI};report=[]
    fg=means.reshape(171*171,26,2).astype(object)
    for r in tests:
        p=r['p']
        assert p in PI
        weights=L['sparse'](r['w'],len(V))
        assert weights[p]==SCALE and [i for i,x in enumerate(weights) if x>0]==[p]
        controls={i for i,a in enumerate(weights) if a<0}
        assert controls and not (controls&used[p]) and not (controls&set(PI))
        used[p].update(controls);counts[p]+=1
        gap=signal(weights,SCALE,B)
        zone=signal(weights,SCALE,ZONE)
        largest=signal(weights,SCALE,list(map(max,B,ZONE)))
        assert 0 < largest <= min(gap,zone)
        maxima=[]
        for kernel in J:
            projection=C['scatter'](weights,offsets,kernel)
            denominator=SCALE*T*sum(kernel.flat)
            assert sum(projection.flat)==sum(kernel.flat)*sum(weights)
            v=projection.ravel()
            use=np.flatnonzero(v)
            result=np.maximum(v[use],0)@fg[use,:,1]+np.minimum(v[use],0)@fg[use,:,0]
            maxima.append(hi(F(max(result),denominator)))
        print('target',offsets[p],len(controls),lo(gap),lo(zone),lo(largest),max(maxima),flush=True)
        assert max(maxima)<0
        report.append(dict(target=offsets[p],controls=[offsets[q] for q in sorted(controls)],
            gap_lower=lo(gap),zone_gap_lower=lo(zone),max_error_rule_gap_lower=lo(largest),
            maximum_foreground_upper=maxima,additive_lower=lo(gap*SCALE/sum(map(abs,weights)))))
    assert set(counts.values())=={4}
    return report

def dark(means,x):
    sky=F(x[-1],D);unit=C['S'];scale=D*(T//unit)
    assert len(x)==14 and min(x[:-1])>=0 and sum(x[:-1])<=32*D and sum(x[:-1])*T+scale<2**63
    assert T%unit==0
    values=np.einsum('ijmkl,m->ijkl',means,np.array(x[:-1],dtype=np.int64),dtype=np.int64,optimize=False)
    values[:,:,:,0]//=scale
    values[:,:,:,1]=(values[:,:,:,1]+scale-1)//scale
    cases=[]
    for endpoint,kernel in enumerate(J):
        for mode in range(2):
            bottom,top=C['predict'](values[:,:,mode,:],kernel)
            ratio=[];slack=[];wrong=[];reserve=[]
            for k,(i,j) in enumerate(offsets):
                a=F(int(bottom[i+50,j+50]),unit*C['J'])+sky-V[k]
                b=F(int(top[i+50,j+50]),unit*C['J'])+sky-V[k]
                if k in PI:
                    wrong.append(max(a,-b)/B[k]);continue
                cost=max(-a,b)
                ratio.append((cost/B[k],k));slack.append(B[k]-cost)
                reserve.append(ZONE[k]-cost)
            assert len(ratio)==6677 and min(wrong)>1 and min(slack)>0
            q,id0=max(ratio)
            cases.append(dict(kernel=endpoint,foreground=mode,checked=len(ratio),worst=offsets[id0],
                              ratio_upper=hi(q),slack_lower=lo(min(slack)),zone_slack_lower=lo(min(reserve)),
                              deleted_ratio_lower=lo(min(wrong))))
            print('zero',str(sky),endpoint,mode,hi(q),lo(min(slack)),lo(min(reserve)),flush=True)
    return dict(foreground_and_sky=x,height_upper=hi(F(int(values.max()),unit)),tests=cases)

def run(fast=False):
    means=get_means(fast)
    rawhash=sha256(means.astype('>i8').tobytes()).hexdigest()
    archive=LAB/'ninth-round'/'records'
    old=json.loads((archive/'corruption.json').read_text())
    assert rawhash==old['mean_field_sha256']
    archived=archive/'witnesses.json'
    prior=json.loads(archived.read_text())
    quad=HERE/'quad.json'
    sparse=json.loads(quad.read_text())
    assert sorted(prior['dropped'])==sorted(map(list,ORIG))
    assert [x[-1] for x in SCENES]==[-1500000,1500000]
    paths=[archived,quad,NINE/'corruption.py',NINE/'fields.py',NINE/'field.cc',SIX/'localization.py']
    return dict(inputs=hashes,files={p.name:L['digest'](p) for p in paths},
        mean_field_sha256=rawhash,denominator=SCALE,amplitude_denominator=D,
        patch=old_tests(means,prior),geometry=C['geometry'](L,prior),
        zero_only=zero_unique(means,sparse),deleted=ORIG,sky_fits=[dark(means,x) for x in SCENES])
if __name__=='__main__':
    result=run('--fast' in sys.argv)
    encoded=json.dumps(result,indent=2,sort_keys=True)+'\n'
    path=HERE/'nominal.json'
    if path.exists():assert path.read_text()==encoded
    else:path.write_text(encoded)
