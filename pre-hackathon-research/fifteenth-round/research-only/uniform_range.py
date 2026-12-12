"""Upper scores valid for every centered response law in the full window."""
from fractions import Fraction as F
import gzip,json,os,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify as check
from edges import choices,blend
from exact import GRID,DEN

def proposal(r,free):
    import numpy as np
    x=r['x']
    rd=145*np.exp((x[-1]-x[-2])/float(check.K[0])) if free else 145.
    return dict(t=np.rint(x[:-2]*GRID).astype(np.int64).tolist(),
                M=round(x[-2]*GRID),rd=round(rd*GRID),ws=np.rint(r['ws']*DEN).astype(np.int64).tolist())

def generate():
    from robust import s,starts,robust,joint
    s.start()
    E=choices(s.z.tolist(),s.centers.tolist(),40000)
    J=joint(E)
    X=starts()
    out={}
    for fr,key in ((True,'free'),(False,'long')):
        out[key]=proposal(robust(J,X,fr),fr)
    with gzip.GzipFile('range.json.gz','wb',mtime=0) as f:
        f.write(json.dumps(out,separators=(',',':')).encode())

def universal(data,E,r,free):
    val=check.sn_upper(data,r,free)
    errors=[];components=[]
    cache={}
    def dist(k):
        if k not in cache:cache[k]=check.forward(r['t'][k],r['M'],r['rd'])
        return cache[k]
    for j,(pair,y,v) in enumerate(zip(E,data.y,data.v)):
        if j==5:
            low=F(0);high=max(F(0),dist(data.N-1)[1]-y)
        else:
            # The infimum of the upper step uses cell ends. The supremum of
            # the lower step uses cell starts. Each step shifts by one node.
            low=min(F(0),min(sum(a*dist(k+1)[0] for k,a in blend(e).items()) for e in pair[1])-y)
            high=max(F(0),max(sum(a*dist(k-1)[1] for k,a in blend(e).items()) for e in pair[0])-y)
        err=(low,high)
        errors.append(err)
        cost=check.squaremax(err)/v
        val+=cost;components.append(check.ceiling(cost))
    for k,(_,b,_) in enumerate(data.bao):
        if k in data.dm:continue
        conditional=F(b)
        for i,e,v in zip(data.dm,errors,data.v):
            conditional+=check.scale(e,data.cov[k][i]/v)[0]
        assert conditional>0
    return check.ceiling(val),components

def verify(data,path,independent):
    record=check.read(independent)
    assert record['mode']=='mean' and record['h']==40000 and record['bias']==0
    assert all(all(abs(z-c) not in (0,40000) for z in data.z) for c in data.centers)
    E=choices(data.z,data.centers,40000)
    baseline=check.verify(data,record);r=check.read(path)
    out={}
    for fr,key in ((True,'free'),(False,'long')):
        cap,components=universal(data,E,r[key],fr)
        out[key]=dict(lower=baseline[key]['lower'],upper=cap,penalty_upper=components)
    out['delta']=[max(0,out['long']['lower']-out['free']['upper']),out['long']['upper']-out['free']['lower']]
    print('All centered common laws, outer bounds',*(v/check.SCORE for v in out['delta']),flush=True)
    return dict(score_denominator=check.SCORE,inputs=check.HASH,profile=out)

if __name__=='__main__':
    if sys.argv[1:]==['--make']:generate()
    else:
        res=verify(check.Data(os.environ['ROOT']),*sys.argv[1:])
        target=Path(sys.argv[1]).with_suffix('').with_suffix('.checked.json')
        if target.exists():assert json.loads(target.read_text())==res
        else:target.write_text(json.dumps(res,indent=2)+'\n')
