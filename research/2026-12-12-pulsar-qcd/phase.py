"""Cover every possible transition density in the excluded intervals."""
from speed import *
def prove_band():
    rows=[]
    for var,ends in [
        (False,['1.590','1.600','1.66','1.75','1.90','2']),
        (True,['1.640','1.68','1.75','1.90','2'])]:
        for idx,(a,b) in enumerate(zip(ends,ends[1:])):
            def prove(g,h,sub,n):
                r=dict(a=a,b=b,m='2.0799995',q='1/3',var=var,g0=g,g1=h,sub=sub,n=n,steps=9,passes=125)
                x=certify(r)
                print(var,a,b,g,h,sub,n,len(x['cover']),flush=True)
                return x
            if idx>0:
                try:
                    rows.append(prove('0',None,5,95))
                    continue
                except ValueError:
                    pass
            edges=['0','.2','.4','.62','.87','1.18',None]
            for g,h in zip(edges,edges[1:]):
                for s,n in [(9,145),(16,205),(24,250)]:
                    try:
                        obj=prove(g,h,s,n)
                        rows.append(obj)
                        break
                    except ValueError as e:
                        print('refine',a,b,g,h,e,flush=True)
                        if s==24:raise
    Path('artifacts/phase.json').write_text(json.dumps(dict(scale=S,hashes=hashes,rows=rows),separators=(',',':'))+'\n')
if __name__=='__main__':prove_band()
