"""Verify the three-pixel counterexample for every fixed sky in [-0.015,0.015]."""
from fractions import Fraction as F
from hashlib import sha256
from math import ceil,floor
from pathlib import Path
import argparse
import json
import runpy
import numpy as np

HERE=Path(__file__).resolve().parent
SCENES=[
    [0,0,2129262700,119589349,0,50837174,73015939,0,0,0,297146,0,19069997,-1500000],
    [0,0,2129932850,119234628,0,50868163,72997254,0,0,0,944517,0,15428223,1500000],
]
DEN=100000000
TICK=10**12


def lower(x):
    return floor(x*TICK)


def upper(x):
    return ceil(x*TICK)


def brightness(t,means,x,require):
    a=x[:-1]
    require(len(a)==13 and min(a)>=0 and sum(a)*t<2**63,'foreground range')
    v=np.einsum('ijmcl,m->ijcl',means,np.array(a,dtype=np.int64),dtype=np.int64,optimize=False)
    results=[]
    for k in range(2):
        lo,hi=v[:,:,k,0],v[:,:,k,1]
        def interval(fn):
            return [lower(F(fn(lo),t*DEN)),upper(F(fn(hi),t*DEN))]
        results.append({'rule':['25 points','continuous'][k],
                        'minimum':interval(lambda a:int(a.min())),
                        'maximum':interval(lambda a:int(a.max())),
                        'sum':interval(lambda a:sum(map(int,a.flat)))})
    return results


def lower_bounds(row,p,D,cap):
    norm=F(sum(abs(v) for _,v in p['effective_pixel_weights']),D)
    A=F(row['gap_lower_trillionths'],TICK)
    E=F(row['error_upper_trillionths'],TICK)
    O=F(row['prices_upper_quintillionths']['outer_peak'],10**18)
    reserve=A-cap*O
    return {'weight_norm':str(norm),'reserve_lower':lower(reserve),
            'additive_ceiling':lower(reserve/norm),
            'multiplier_ceiling':lower(1+reserve/E),
            'unit_mass_kernel_L1_ceiling':lower(2*reserve/(cap*norm)) if cap==32 else None}


def verify(C,L,args):
    require=L['require']
    paths=[Path(__file__),args.localization,args.corruption]
    paths.extend(args.corruption.parent/s for s in ['field.cc','fields.py'])
    paths.append(args.witnesses)
    record=json.loads(paths[-1].read_text())
    hashes,inputs=L['data'](args.root)
    means,orders=C['fields']['fields'](L)
    lower_record=C['detector_proof'](L,inputs,means,record)
    upper_records=[]
    require([r[-1] for r in SCENES]==[-1500000,1500000],'sky endpoints')
    for x in SCENES:
        case=dict(record,zero_source_amplitudes_then_sky=x,scene_denominator=DEN)
        fit=C['dark_fit'](inputs,means,case)
        stats=brightness(C['T'],means,x,require)
        upper_records.append({'amplitudes_then_sky':x,'dark_fit':fit,'pre_convolution_trillionths':stats})
    tests={str(h):[lower_bounds(row,p,record['weight_denominator'],h)
                  for row,p in zip(lower_record['tests'],record['projections'],strict=True)]
           for h in (100000,32)}
    cases=[fit for a in upper_records for fit in a['dark_fit']['cases']]
    peaks=[p for a in upper_records for p in a['pre_convolution_trillionths']]
    H=max(v['maximum'][1] for v in peaks)
    h=min(v['minimum'][0] for v in peaks)
    slack=min(v['minimum_slack_lower_trillionths'] for v in cases)
    ratio=max(v['maximum_ratio_upper_trillionths'] for v in cases)
    require(0<=h<H<32*TICK and slack>0 and ratio<TICK,'height and slack')
    kernel=lower(F(2*slack,H))
    kernel_range=lower(F(2*slack,H-h))
    intervals={}
    for key,group in tests.items():
        upper_mult=min(v['multiplier_ceiling'] for v in group)
        upper_add=min(v['additive_ceiling'] for v in group)
        require(upper_mult>TICK and upper_add>0,'detector reserve')
        intervals[key]={'multiplier_closed_open':[ratio,upper_mult],
                        'additive_closed_open':[-slack,upper_add]}
    joint_kernel=min(kernel,min(v['unit_mass_kernel_L1_ceiling'] for v in tests['32']))
    require(joint_kernel>0,'kernel reserve')
    return {'scope':'Pre-event F277W. Direct limits only. Fixed sky throughout [-0.015,0.015].',
            'hashes':hashes,'program_hashes':{p.name:L['digest'](p) for p in paths},
            'mean_field_sha256':sha256(means.astype('>i8').tobytes()).hexdigest(),
            'simpson_subintervals':orders,'scene_denominator':DEN,'upper':upper_records,
            'lower':lower_record,'geometry':C['geometry'](L,record),
            'sensitivity_trillionths':{'detector_tests_by_outer_peak':tests,
            'dark_fit':{'maximum_height_upper':H,'minimum_height_lower':h,
                        'unit_mass_kernel_L1_ceiling':kernel,'range_kernel_L1_ceiling':kernel_range,
                        'slack_lower':slack,'ratio_upper':ratio},
            'exact_count_two':{'intervals_by_outer_peak':intervals,
                'strict_unit_mass_kernel_L1_ceiling_for_total_height_32':joint_kernel}}}


def main():
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--localization',type=Path)
    p.add_argument('--corruption',type=Path,default=HERE/'corruption.py')
    p.add_argument('--witnesses',type=Path)
    args=p.parse_args()
    lab=args.root/'pre-hackathon-research'
    if args.localization is None:
        args.localization=lab/'sixth-round'/'research-only'/'localization.py'
    if args.witnesses is None:
        args.witnesses=lab/'ninth-round'/'records'/'witnesses.json'
    C=runpy.run_path(str(args.corruption))
    L=runpy.run_path(str(args.localization))
    result=verify(C,L,args)
    args.output.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    main()
