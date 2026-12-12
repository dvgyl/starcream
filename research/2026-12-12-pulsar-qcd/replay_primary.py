"""Verify all stored integer witnesses at the original precision."""
from stellar import *
from bridge import build
assert __debug__ and S==10**13
assert build()==json.loads(Path('artifacts/bridge.json').read_text())
for name in ['phase','speed','refine','upper']:
    cert=json.loads(Path('artifacts/'+name+'.json').read_text())
    assert cert['hashes']==hashes and cert['scale']==S
    count=0
    for case in cert['rows']:
        evaluate=setup(**case['parameters'])
        edge=S//8
        for left,right,k,mass,excess in case['cover']:
            assert left==edge and right>left and excess>0
            assert evaluate(left,right)==(k,mass,excess)
            count+=1
            edge=right
        assert 2*edge==S
    print(name,count,flush=True)
