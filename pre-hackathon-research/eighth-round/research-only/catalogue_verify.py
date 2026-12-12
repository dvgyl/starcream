"""Check a catalogue bracket from stored optical bounds and the raw detector data.

Run with ROOT OUTPUT PROOF [PROOF ...]. The optical enclosures themselves
require the separate area program. This replay uses rational arithmetic.
"""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from collections import defaultdict
import math
import sys
import json
from astropy.io import fits

if not __debug__:
    raise RuntimeError('Enable assertions.')
root=Path(sys.argv[1])
output=Path(sys.argv[2])
record_dir=root/'pre-hackathon-research'
ref=record_dir/'second-round/records/lensing-extended-aperture.json'
audit=record_dir/'fifth-round/records/boundary-audit.json'
image=root/'datasets/cowls/M25/COSJ100018+022138/F277W/data.fits'
def digest(p):
    return sha256(p.read_bytes()).hexdigest()
def read(p):
    return json.loads(p.read_bytes())
def pair(x):
    return [x.numerator,x.denominator]

e=read(ref)
points=e['measurements']['offsets']
lookup={tuple(p):k for k,p in enumerate(points)}
obs=fits.getdata(image).astype(float).tolist()
d=[]
allow=[]
for i,j in points:
    y,x=104+i,104+j
    v=F(obs[y][x])
    g=max(abs(v-F(obs[y+u][x+w])) for u,w in [(1,0),(0,1),(-1,0),(0,-1)])
    d.append(v)
    allow.append(F(2,25)+g/10)
def add(x):
    return x+[x[i]-x[j] for i,j in e['pairs']]
data=add(d)
radius=e['measurements']['radii']
guard=e['measurements']['systematic_floor'].copy()
assert len(points)==6680 and len(data)==6688
for i,old,new in read(audit)['neighbour_audit']['index_old_new_nano']:
    assert guard[i]==old and 0<new<old
    guard[i]=new
W=10**10
U=10**9
D=2**60
assert all(0<F(x,U)<=y for x,y in zip(guard,allow,strict=True))
def check_record(path):
    r=read(path)
    for x in (ref,audit,image):
        assert r['inputs_sha256'][x.name]==digest(x)
    assert (r['model_denominator'],r['coefficient_denominator'],r['signal_denominator'])==(D,W,U)
    neg=r['projection']
    weights=[0]*len(points)
    for i,j,w in neg['weights']:
        index=lookup[i,j]
        assert weights[index]==0
        weights[index]=w
    w=weights+neg['pair_weights']
    folded=weights.copy()
    for (i,j),delta in zip(e['pairs'],neg['pair_weights'],strict=True):
        folded[i]+=delta
        folded[j]-=delta
    assert sum(folded)==sum(weights)<=0
    ctl=sum(a*b for a,b in zip(data,w,strict=True))/W
    stat=sum(a*abs(b) for a,b in zip(radius,w,strict=True))
    cost=sum(a*abs(b) for a,b in zip(allow,folded,strict=True))/W
    sky_floor=F(0) if r['sky_floor'] is None else F(r['sky_floor'])
    assert r['sky_floor'] is not None or sum(weights)==0
    sky=sky_floor*sum(weights)/W
    budget=dict(signal=math.floor(ctl*U),stat=math.ceil(F(stat,W)),systematic=math.ceil(cost*U),
                sky=math.ceil(sky*U),weight_sum=sum(weights))
    assert neg['budget']==budget
    assert len(neg['column_upper'])==589
    peak=max(0,neg['outer_upper'],max(neg['column_upper']))
    assert peak==neg['peak']
    full=budget['signal']-budget['stat']-budget['sky']-1
    assert full==neg['required_before_systematic']
    low=F(full-peak*r['cap'],budget['systematic'])
    assert pair(low)==r['systematic_lower']
    assert low<=(ctl-F(stat,U*W)-sky-F(peak*r['cap'],U))/cost

    fit=r['fit']
    x=dict(fit['x_nonzero'])
    assert len(x)==len(fit['x_nonzero'])
    baseline=x.pop(913)
    assert baseline==fit['sky']
    assert r['sky_floor'] is None or F(baseline,W)>=sky_floor
    assert all(v>=0 and 0<=k<913 and (k>=900 or (3<=k//30<27 and 3<=k%30<27)) for k,v in x.items())
    assert sum(x.values())==fit['amplitude_sum']<=W*r['cap']
    shifts=fit['systematic_h']
    high=max(F(abs(v),10*g) for v,g in zip(shifts,guard,strict=True))
    assert pair(high)==r['systematic_upper']
    correction=add([h+baseline for h in shifts])
    slack=[]
    for (l,h),v,o,t in zip(fit['source_plus_foreground_bounds'],correction,data,radius,strict=True):
        assert l<=h
        error=max(F(h,D)+F(v,W)-o,o-F(l,D)-F(v,W))
        slack.append(F(t,U)-error)
    assert len(slack)==fit['checked']==6688 and min(slack)>=F(1,U)
    assert min(slack)>=F(fit['minimum_slack'],fit['slack_denominator'])
    assert low<=high and pair(high-low)==r['bracket_width']
    return dict(record=path.name,sha256=digest(path),systematic_low=pair(low),systematic_high=pair(high),
                lower_trillionths=math.floor(low*10**12),upper_trillionths=math.ceil(high*10**12),
                min_slack_raw=pair(min(slack)),checked_rows=len(slack),checked_inner_columns=589,
                cap=r['cap'],origin_eighths=r['origin_eighths'])
results=[check_record(Path(f)) for f in sys.argv[3:]]
assert results
out=dict(scope='Stored optical bounds checked against raw data, rational detector costs and guarded shift limits. This check does not recompute the ray bounds.',
         inputs_sha256={p.name:digest(p) for p in [Path(__file__),ref,audit,image]},checks=results)
with output.open('x') as f:
    json.dump(out,f,indent=2)
    f.write('\n')
for item in results:
    print(item['record'],item['lower_trillionths'],item['upper_trillionths'])
