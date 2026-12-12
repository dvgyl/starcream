"""Read raw binary64 words again and verify the primal, dual and mixture certificates."""
from fetch import *
from fractions import Fraction as F
import json,zipfile,pickletools,struct
from itertools import pairwise
from math import floor,ceil
from pathlib import Path
from bisect import bisect_left,bisect_right
assert __debug__
art=Path('artifacts')
D=10**12
def read(name):return json.loads((art/(name+'.json')).read_text())
def rational(word):
    mant=word%2**52; power=word>>52
    assert 0<=power<2047
    return (mant+(2**52 if power else 0))*F(2)**(max(1,power)-1075)
def interval(y):return [floor(y*D),ceil(y*D)]
def model(m):
    d=read(m); f=read(m+'.matching')
    assert d['sha256']==FILES[m] and d['file']==check(m).name and d['bytes']==path(m).stat().st_size
    with zipfile.ZipFile(path(m)) as z:
        stream=z.read('grid_PDF_data.npy')
    blocks={}
    for op,v,index in pickletools.genops(stream[10+int.from_bytes(stream[8:10],'little'):]):
        if op.name=='BINUNICODE' and v in ('M1','pdf_M1','pdf2D_M2M1'):name=v
        if op.name=='BINBYTES' and name:
            blocks[name]=[(i,rational(w)) for i,(w,) in enumerate(struct.iter_unpack('<Q',v)) if w]
            name=None
    arrays={}
    for key in ['M1','pdf_M1','sum_pdf2D_M2M1_over_M2']:
        den,x=d[key]
        arrays[key]=[F(t,den) for t in x]; assert len(x)==500
    nz=[(i*500+j,F(w,den)) for i,j,w in d['joint_nonzero_row_column_numerator']]
    assert nz==blocks['pdf2D_M2M1']
    for key in ['M1','pdf_M1']:
        assert [(j,w) for j,w in enumerate(arrays[key]) if w]==blocks[key]
    out=[F(0)]*500
    for i,w in nz:out[i%500]+=w
    assert out==arrays['sum_pdf2D_M2M1_over_M2']
    X=arrays['M1']
    A=[w/sum(arrays['pdf_M1']) for w in arrays['pdf_M1']]
    B=[w/sum(out) for w in out]
    ftotal=f['denominator']; source=B.copy(); sink=A.copy()
    for i,j,z in f['flow']:
        assert 0<=i<500 and 0<=j<500 and abs(i-j)<=1 and z>0
        source[i]-=F(z,ftotal);sink[j]-=F(z,ftotal)
    assert min(source+sink)>=0
    S=set(f['source_cut'])
    N={j for j in range(500) if any(abs(j-i)<=1 for i in S)}
    assert N==set(f['neighbors'])
    cut=sum(B[i] for i in S)-sum(A[j] for j in N)
    assert cut==F(f['lost'],ftotal)==sum(source)==sum(sink)
    assert interval(cut)==f['lost_interval_1e12']
    assert interval(sum(abs(b-a) for a,b in zip(A,B))/2)==f['TV_1e12']
    return X,A,B,cut
def main():
    q=read('thresholds')
    models=[model(m) for m in FILES]
    X=models[0][0]
    E=[X[0]]+[(x+y)/2 for x,y in pairwise(X)]+[X[-1]]
    assert q['edges']==list(map(str,E)) and all(x==X for x,*_ in models)
    def tails(t,weights):
        return (sum(weights[bisect_left(E[:-1],t):],F()),sum(weights[bisect_left(E[1:],t):],F()))
    def tail_grid(weights):
        s=F(1);out=[s]
        for v in weights:
            s-=v;out.append(s)
        return out
    tables=[(tail_grid(a),tail_grid(b)) for x,a,b,cut in models[1:]]
    def stats(t):
        i=bisect_left(E[:-1],t);j=bisect_left(E[1:],t)
        aa=[a[j] for a,b in tables];bb=[b[i] for a,b in tables]
        shape=[b-a for a,b in zip(aa,bb)]
        # Extremal shared and disjoint components of a coupling.
        g=min(shape);h=min(y-x for x in aa for y in bb)
        r=0 if g<=0 else 1 if h>=0 else g/(g-h)
        return [interval(w) for w in [g,h,r]]
    assert len(q['rows'])==500
    for k,(a,b) in enumerate(pairwise(E)):
        assert a<b
        assert stats((a+b)/2)==stats(b)==q['rows'][k]
    assert stats(E[0])==stats(E[-1]+1)==[[0,0]]*3
    for key,d in q['hundredths'].items():
        t=F(sum(map(int,key.split('+'))),100)
        for name,w in zip('AB',models[0][1:3]):
            a,b=tails(t,w)
            assert interval(a)==d[name+'min'] and interval(b)==d[name+'max']
            assert interval(sum(v for x,v in zip(X,w) if x>=t))==d[name]
        assert stats(t)==[d[n] for n in ['same','cross','critical']]
    # The same Hall cut works for every common mixture and is tight for one vertex.
    cuts=[sum(B[229:458])-sum(A[228:459]) for X,A,B,c in models[1:]]
    assert min(cuts)==models[1][3]
    result=dict(attribution=q['attribution'],threshold_rows=500,states_checked=1002,source=[229,457],dest=[228,458],
        same_mixture_min=str(min(cuts)),cuts_per_model=list(map(str,cuts)),same_mixture_min_1e12=interval(min(cuts)))
    (art/'timing-check.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
    print('Certified',result['same_mixture_min_1e12'])
if __name__=='__main__':main()
