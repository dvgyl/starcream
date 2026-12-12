"""Check two fixed centered response laws. Each law is common to both fits."""
from pathlib import Path
import gzip
import json
import os
import sys
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parent))
from edges import atom
import verify as check

def law(z,centers,rule,eps):
    assert rule in ('A','B') and 0<eps<=50
    h=40000
    assert len(centers)==6 and z[0]<centers[0]-h
    assert centers[-2]+h<z[-1]<centers[-1]-h
    # Offsets are in millionths of one redshift unit.
    # Replace each atom with a uniform density of half-width eps/2.
    points=[(-29350+eps,25720+eps),(-6820+eps,27680+eps),
            (-h+eps,1850+eps),(( -21890 if rule=='A' else -7830)-eps,h-eps),(0,0),(0,0)]
    res=[]
    assert all(any(a+h<x<b-h for x in z) for a,b in zip(centers,centers[1:]))
    for j,(c,(p,q)) in enumerate(zip(centers,points)):
        assert -h<p<=0<=q<h
        a=F(-p,q-p) if q!=p else F(0)
        assert (1-a)*p+a*q==0 and 0<=a<=1
        for x in (p,q):
            assert abs(x)+eps/2<=h and all(abs(c+x-u)>eps/2 for u in z)
        pair=[]
        for d in (0,1):
            i=atom(z,c+p,d);k=atom(z,c+q,d)
            if i==len(z) or k==len(z):
                assert i==k==len(z) and j==5 and not d
                e=()
            else:
                assert 0<=i<=k<len(z)
                e=(i,k,a,p,q)
            pair.append([e])
        res.append(pair)
    return res

def make():
    import solver as s
    s.start()
    for rule in ('A','B'):
        for eps in (F(1,10**8),F(10),F(50)):
            E=law(s.z.tolist(),s.centers.tolist(),rule,eps)
            record=dict(kind='common.centered.v1',rule=rule,eps=str(eps),sn=s.compressed_witness(s.snfit,False))
            for key,free in [('free',True),('long',False)]:
                record[key]=s.branch(E,free,s.snfit['x'])
            path='common-'+rule+'-'+str(eps).replace('/','_')+'.json.gz'
            with gzip.GzipFile(path,'wb',mtime=0,compresslevel=5) as out:
                out.write(json.dumps(record,separators=(',',':')).encode())

def verify(data,record):
    assert record['kind']=='common.centered.v1'
    rule=record['rule'];eps=F(record['eps'])
    E=law(data.z,data.centers,rule,eps)
    sn,_,_=check.dual(data,record['sn'],None,False)
    exterior=sn+check.floor(min(y*y/(4*v) for y,v in zip(data.y,data.v)))
    res=dict(rule=rule,eps=str(eps))
    for key,free in [('free',True),('long',False)]:
        r=record[key]
        hi,chosen=check.upper(data,r['upper'],E,free)
        lo,ratio,loss=check.dual(data,r['tree'],E,free,record['sn']['ws'])
        assert lo<=hi<=exterior
        res[key]=dict(lower=lo,upper=hi,rd=r['upper']['rd'],M=r['upper']['M'],ratio_upper=ratio,loss_upper=loss,selected=chosen)
    a=res['long'];b=res['free']
    res['delta']=[max(0,a['lower']-b['upper']),a['upper']-b['lower']]
    print(rule,str(eps),b['lower']/check.SCORE,a['lower']/check.SCORE,
          'delta',*(v/check.SCORE for v in res['delta']),flush=True)
    return res

if __name__=='__main__':
    assert len(sys.argv)>1
    if sys.argv[1:]==['--make']:
        make()
    else:
        data=check.Data(os.environ['ROOT'])
        for path in sys.argv[1:]:
            res=verify(data,check.read(path))
            summary=dict(inputs=check.HASH,score_denominator=check.SCORE,rd_M_denominator=check.GRID,profile=res)
            target=Path(path).with_suffix('').with_suffix('.checked.json')
            if target.exists():assert json.loads(target.read_text())==summary
            else:target.write_text(json.dumps(summary,indent=2)+'\n')
