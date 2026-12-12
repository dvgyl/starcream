"""Compare an independent proof with the archived upper bounds after calculation."""
import json
from hashlib import sha256
from pathlib import Path
import sys
def load(file):
    content=file.read_bytes()
    return json.loads(content),sha256(content).hexdigest()
def compare(root,proof):
    new,new_digest=load(proof)
    old,old_digest=load(root/'pre-hackathon-research/third-round/records/fine-optical-128.json')
    assert old_digest=='48aea29f4ae3f706dc9095331a9e8ef0621e981a1afe54531e28bf3375de5374'
    assert len(new['results'])==28
    lookup={(tuple(r['box_micro']),r['axis']):r for r in new['results']}
    report={'reference_sha256':old_digest,'proof_sha256':new_digest,'comparisons':[],
        'matched_source':0,'matched_foreground':0,'different':[]}
    for a in old['results']:
        box=a['box_micro']
        for v in a['levels']:
            n=v['samples_per_axis']
            row=lookup.pop((tuple(box),n))
            budget=new['budgets'][row['budget_index']]
            assert budget['new_offsets']==a['extra_pixels']
            assert budget['weight_sum']==a['budget']['w_sum']
            assert budget['absolute_folded_sum']==a['folded_weight_norm']
            assert all(a['budget'][k]==budget[k] for k in ['signal','stat','systematic','sky'])
            assert row['gap']==v['margin']>0 and row['max_column']==v['max_column']
            assert len(row['upper'])==len(v['projection_upper'])==797
            match=0
            for index,(old_bound,bound) in enumerate(zip(v['projection_upper'],row['upper'])):
                if old_bound!=bound:
                    report['different'].append([box,n,index,old_bound,bound])
                else:
                    match+=1
                    report['matched_source' if index<784 else 'matched_foreground']+=1
            report['comparisons'].append({'box_micro':box,'rays':n*n,'matched':match,'gap':row['gap']})
    assert not lookup
    return report
if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=3:
        sys.exit('Use python3 -IB compare.py PROJECT_ROOT PROOF')
    print(json.dumps(compare(Path(sys.argv[1]),Path(sys.argv[2])),separators=(',',':')))
