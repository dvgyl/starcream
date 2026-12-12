"""Transfer the finite-grid proofs to the integrated foreground with stored intervals."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json
import math
import sys

def read(p):
    buf=p.read_bytes()
    return json.loads(buf),sha256(buf).hexdigest()

def calculate(root,area_file,finite_fit_file,finite_exclusion_file):
    data,did=read(root/'pre-hackathon-research/second-round/records/lensing-extended-aperture.json')
    area,aid=read(area_file)
    fit,fid=read(finite_fit_file)
    exc,eid=read(finite_exclusion_file)
    assert did==area['inputs_sha256']['lensing-extended-aperture.json']
    assert did in fit['hashes'].values() and did in exc['input_sha256'].values()
    assert area['inputs_sha256']['trial1.json']==fit['hashes']['trial']
    assert area['inputs_sha256']['new_weights.json']==eid
    assert area['model_denominator']==2**60
    assert area['foreground_order']==['25 samples, exact and binary64','uniform detector area']
    assert area['scene']['N']==30 and fit['amplitude_numerator']==area['scene']['amplitude_sum']
    assert fit['sky_numerator']==area['scene']['sky']==-150000000
    original,integrated=area['scene']['foreground']
    assert len(original)==len(integrated)==6680
    assert all(type(a)==type(b)==int and a<=b for a,b in original+integrated)
    delta=[(c-b,d-a) for (a,b),(c,d) in zip(original,integrated)]
    delta.extend((delta[i][0]-delta[j][1],delta[i][1]-delta[j][0]) for i,j in data['pairs'])
    radii=data['measurements']['radii']
    assert len(delta)==len(radii)==6688
    change=[F(10**9*max(abs(a),abs(b)),r*2**60) for (a,b),r in zip(delta,radii)]
    increase=math.ceil(10**12*max(change))
    size=[250,500]
    frequency=[4,16,64,256,1024,4096,16384]
    bounds={x['rays']:x['statistical_upper_trillionths'] for x in fit['levels'] if x['half_widths_millionths']==size}
    assert sorted(bounds)==frequency and max(bounds.values())+increase<10**12
    budget=exc['budgets'][0]; weights=area['exclusions'][0]
    assert budget['weights']==weights['direct_weights'] and budget['pair_weights']==weights['pair_weights']
    assert budget['weight_sum']==weights['budget']['w_sum']
    for k in ['signal','stat','systematic','sky']:assert budget[k]==weights['budget'][k]
    total=budget['signal']-budget['stat']-budget['systematic']-budget['sky']-1
    assert total==budget['required']
    fg=[math.ceil(F(v*10**9,2**60)) for u,v in weights['foreground'][1]]
    assert len(fg)==13
    gaps={}
    for r in exc['results']:
        if r['budget_index']!=0:continue
        assert r['width_micro']==size and len(r['upper'])==797
        peak=max(0,max(fg),max(r['upper'][:784]))
        gaps[r['axis']**2]=total-32*peak
    assert sorted(gaps)==frequency and min(gaps.values())>0
    return {'scope':'Stored interval transfer for the same discrete source rules with a uniform area foreground. The original binary64 reference coefficients are fixed.',
        'input_sha256':{'measurements':did,'area':aid,'discrete_fit':fid,'discrete_exclusion':eid,
            'source':sha256(Path(__file__).read_bytes()).hexdigest()},
        'widths_micro':size,'largest_change_row':change.index(max(change)),
        'max_change_fraction':[str(max(change).numerator),str(max(change).denominator)],
        'max_change_trillionths':increase,'max_statistical_ratio_trillionths':max(bounds.values())+increase,
        'integrated_foreground_upper_billionths':fg,'min_exclusion_gap_billionths':min(gaps.values()),
        'levels':[{'rays':n,'statistical_ratio_trillionths':bounds[n]+increase,'ten_pixel_gap_billionths':gaps[n]} for n in frequency]}

if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=5:
        sys.exit('Use python3 -IB foreground_change.py PROJECT_ROOT AREA PROOF1 NEW_WEIGHTS')
    print(json.dumps(calculate(*map(Path,sys.argv[1:])),indent=2))
