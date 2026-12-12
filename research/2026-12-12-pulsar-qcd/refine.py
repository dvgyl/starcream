"""Refine the two intervals adjacent to the excluded domains."""
from speed import *
def refine():
    extra=[]
    for var,lo_,hi_,splits in [(False,'1.588','1.590',['0','.14','.28','.42','.58','.76','.99','1.26',None]),
                               (True,'1.638','1.640',['0','.15','.30','.46','.63','.83','1.05','1.32',None])]:
        for g,h in zip(splits,splits[1:]):
            for sub,n in [(24,235),(36,280),(52,340)]:
                r=dict(a=lo_,b=hi_,m='2.0799995',q='1/3',var=var,g0=g,g1=h,sub=sub,n=n,steps=10,passes=150)
                try:
                    obj=certify(r)
                    print(lo_,g,h,sub,len(obj['cover']),flush=True)
                    extra.append(obj)
                    break
                except ValueError as e:
                    print('retry',lo_,g,h,sub,e,flush=True)
                    if sub==52:raise
    Path('artifacts/refine.json').write_text(json.dumps(dict(scale=S,hashes=hashes,rows=extra),separators=(',',':'))+'\n')
if __name__=='__main__':refine()
