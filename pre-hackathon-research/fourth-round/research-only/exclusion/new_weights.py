"""Check selected numerical detector weights with integer inequalities at every sampling level."""
from pathlib import Path
import json
import runpy
import sys
from tempfile import TemporaryDirectory

G=Path(__file__).resolve().parent
shared=runpy.run_path(str(G/'shared.py'))
check=shared['check']
def verify(root,source,output):
    records,images=check['load'](root)
    original,extended,*proofs=records
    data,noise,mask,psf=images
    detector,stats=check['detector'](data,noise,mask,original,extended)
    kernel,info=check['kernel'](psf)
    index=[14,10,7,5,9,12]
    raw=json.loads(source.read_bytes())
    selected=[raw['solutions'][k] for k in index]
    for q in selected:
        known=next(p for p in proofs if len(p['new_offsets'])==q['allowed'])
        assert set(map(tuple,q['new_offsets']))<=set(map(tuple,known['new_offsets']))
        assert q['status']=='candidate'
    maps,budgets=zip(*(check['project'](q,detector,kernel) for q in selected))
    fg=check['foreground'](maps,kernel[1])
    summary={'detector':stats,'kernel':info,'budgets':budgets,'selected_indices':index,
        'scope':'Research calculation for nonnegative source and foreground amplitudes with one shared lens setting per column. Each box uses its own detector weights.',
        'source_sha256':{name:check['digest'](G/name) for name in ('new_weights.py','check.py','columns.c','shared.py','shared.c')},
        'input_sha256':{str(p):d for p,d in check['INPUT'].items()},'candidates_sha256':check['digest'](source),
        'amplitude_cap':32,'sky_minimum':[-15,1000],'signal_denominator':check['UNIT'],'weight_denominator':check['WT'],
        'coefficient_denominator':2**56,'node_denominator':6000000*2**30,'source_mean_denominator':check['DEN'],
        'max_source_terms_order':['centre','b_slope','shear_slope','absolute_remainder'],
        'max_source_terms_denominator':str(check['WT']*kernel[1]*check['DEN']),
        'parameter_units':'Half-widths are in millionths. The centre is b=1.2 and gamma1=-0.178.',
        'column_rule':'Sum centre and slopes with signed kernel weights. Sum the error with absolute weights. Add the absolute values of the two resulting slopes and the error to the centre. Round the result up.',
        'interpretation':'Only a strictly positive gap proves exclusion. A nonpositive gap leaves the question open.'}
    widths=[q['width_micro'] for q in selected]
    ns=[2,4,8,16,32,64,128]
    with TemporaryDirectory() as temp:
        lib=shared['bind'](temp)
        summary['results']=shared['evaluate'](lib,ns,widths,list(range(len(index))),maps,kernel[1],budgets,fg)
    summary['worst']=[]
    for k,name in enumerate(index):
        worst=min((r for r in summary['results'] if r['budget_index']==k),key=lambda r:r['gap'])
        summary['worst'].append({'candidate':name,'budget_index':k,'extra_count':len(selected[k]['new_offsets']),
            'width_micro':widths[k],'gap':worst['gap'],'rays':worst['axis']**2,'max_indices':worst['max_indices']})
    with output.open('x') as f:
        json.dump(summary,f,separators=(',',':'),sort_keys=True)
        f.write('\n')
    print(check['digest'](output))
if __name__=='__main__':
    if len(sys.argv)!=4 or not __debug__:
        sys.exit('Use python3 -IB new_weights.py PROJECT_ROOT CANDIDATES NEW_OUTPUT_PATH')
    verify(*map(Path,sys.argv[1:]))
