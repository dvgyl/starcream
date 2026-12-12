"""Verify localization if one measured pixel is removed."""
import argparse
from fractions import Fraction as F
from pathlib import Path
import json
import runpy

HERE=Path(__file__).resolve().parent
M=runpy.run_path(str(HERE/'mixtures.py'))
L=M['L']
require=L['require']


def verify(record,D,inputs,grid):
    offsets,_,obs,sys,radii,_,_=inputs
    require(record['contrast_weights']==[],'direct pixel weights only')
    w=L['sparse'](record['effective_pixel_weights'],6680)
    signed=L['one_projection'](record,D,inputs,grid)
    clipped=M['check'](record,D,inputs,grid,signed)
    # Use the larger verified price at either endpoint.
    prices={k:F(v,10**18) for k,v in signed['prices_upper_quintillionths'].items()}
    sky=F(sum(w),D)*L['SKY']
    signal=sum(a*v for a,v in zip(w,obs,strict=True))/D
    budgets=[]
    for k in range(2):
        if k==0:
            errors=[s+F(r,L['B']) for s,r in zip(sys,radii[:6680],strict=True)]
        else:
            errors=[F('.400') if i*i+j*j<=16 else F('.185') for i,j in offsets]
        cost=sum(abs(a)*v for a,v in zip(w,errors,strict=True))/D
        A=signal-cost-sky
        slack=A-100000*prices['remote_peak']
        require(slack>0,'insufficient slack')
        budgets.append({'model':['nominal','two zones'][k],
                        'cost_upper_trillionths':L['upper'](cost),
                        'gap_lower_trillionths':L['lower'](A),
                        'dark_outer_peak_threshold':L['lower'](A/prices['remote_peak'],0),
                        'dark_outer_sum_threshold':L['lower'](A/prices['remote_sum'],0),
                        'reserve_lower_trillionths':L['lower'](slack),
                        'patch_peak_lower_trillionths':L['lower'](slack/prices['patch_peak']),
                        'patch_sum_lower_trillionths':L['lower'](slack/prices['patch_sum']),
                        'clipped_uncapped_peak_lower_trillionths':L['lower'](A/prices['patch_peak']),
                        'clipped_uncapped_sum_lower_trillionths':L['lower'](A/prices['patch_sum'])})
    return {'patch':record['target_rectangle'],'support_size':sum(x!=0 for x in w),
            'only_positive_offset':clipped['only_positive_offset'],
            'signed_projection_sha256':signed['projection_sha256'],
            'signal_lower_trillionths':L['lower'](signal),'sky_upper_trillionths':L['upper'](sky),
            'signed_fg_upper_quadrillionths':signed['foreground_upper_quadrillionths'],
            'clipped_fg_upper_quadrillionths':clipped['clipped_foreground_upper_quadrillionths'],
            'prices_upper_quintillionths':signed['prices_upper_quintillionths'],
            'cases':budgets}, {i for i,v in enumerate(w) if v}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    base=json.loads((HERE/'projections.json').read_text())
    alt=json.loads((HERE/'disjoint-weights.json').read_text())
    require(base['denominator']==alt['denominator'],'weight denominator')
    weights=[alt['projection'],base['projections'][2]]
    require([v['target_rectangle'] for v in weights]==[[-2,2,-7,-5],[-5,5,-9,-6]],'patches')
    hashes,inputs=L['data'](args.root)
    grid=L['foreground']()
    (a,u),(b,v)=[verify(p,base['denominator'],inputs,grid) for p in weights]
    require(not u.intersection(v),'shared detector')
    for k in (0,1):
        require(len(a['cases'])==len(b['cases'])==2,'two budgets')
    files=['disjoint.py','localization.py','mixtures.py','projections.json','disjoint-weights.json']
    output={'scope':'Pre-event F277W. Two disjoint direct-pixel tests. One arbitrary detector pixel can be removed. Keep the specified limits on every other detector pixel.',
            'hashes':hashes,'replay_hashes':{name:L['digest'](HERE/name) for name in files},
            'weight_denominator':base['denominator'],'sky_floor':'-0.015','outer_peak_limit':100000,
            'two_zone_limits':['0.400 for centre radius at most 4 pixels','0.185 for the other pixels'],
            'intersection_size':len(u.intersection(v)),'union_size':len(u|v),'tests':[a,b]}
    args.output.write_text(json.dumps(output,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
