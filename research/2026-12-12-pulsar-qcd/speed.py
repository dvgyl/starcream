"""Prove stepwise lower limits for the squared speed. No interpolation between tests."""
from stellar import *
def certify(r):
    test=setup(**r)
    return dict(parameters=r,cover=cover(test,S//8,S//2,17))
def prove_speed(upper_only=False):
    # Rows are candidate values in thousandths. Every row must pass an interval check.
    masses=[195,200,204,205,206,207,208]
    suggestions=[
    [271,283,292,295,297,300,302],[277,289,299,302,304,307,310],
    [283,295,306,309,312,314,317],[288,302,313,316,318,321,324],
    [294,308,319,322,325,328,331],[300,314,326,329,332,335,338],
    [305,320,333,336,339,342,345],[311,326,339,342,346,349,352],
    [316,332,345,349,352,356,359],[321,338,351,355,359,362,366],
    [326,343,358,361,365,369,372],[331,349,363,367,371,375,379],
    [335,354,369,373,377,381,385]]
    results=[]
    for i,line in enumerate(suggestions):
        a=F(140+5*i,100);b=min(F(2),a+F(1,20))
        checks=[]
        for m,q in zip(masses,line):
            r=dict(a=str(a),b=str(b),m=str(F(m,100)-F('.0000005')),q=str(F(q,1000)),sub=3,n=80,steps=6,passes=65)
            if upper_only:
                q-=1 if a<=F('1.85') else 2
                r.update(upper_only=True,q=str(F(q,1000)))
            # A failed search is never a certificate.
            while True:
                try:
                    obj=certify(r)
                    break
                except ValueError:
                    q-=1
                    assert q>=250
                    r['q']=str(F(q,1000))
            checks.append(q)
            results.append(obj)
        print(str(a),checks,flush=True)
    Path('artifacts/upper.json' if upper_only else 'artifacts/speed.json').write_text(json.dumps(dict(scale=S,hashes=hashes,masses=masses,rows=results),separators=(',',':'))+'\n')
if __name__=='__main__':prove_speed('--upper' in sys.argv)
