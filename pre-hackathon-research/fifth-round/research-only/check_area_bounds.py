"""Check area records with Python integers. Run with ROOT OUTPUT RECORD [RECORD ...].

The input coefficient bounds are an assumption. This program does not rebuild
the optics. It checks the stored inequalities by a separate calculation.
"""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import json
import sys

if not __debug__:
    raise RuntimeError('Enable assertions.')
root=Path(sys.argv[1])
target=Path(sys.argv[2])
research=root/'pre-hackathon-research'
second=research/'second-round/records'
fourth=research/'fourth-round/records'
def read(path):
    return json.loads(path.read_bytes())
def digest(path):
    return sha256(path.read_bytes()).hexdigest()
ref=second/'lensing-extended-aperture.json'
e=read(ref)
m=e['measurements']
edges=e['pairs']
assert len(edges)==8 and len(m['offsets'])==6680
D=2**60
W=10**10
U=10**9
def ceil_fraction(x):
    return -(-x.numerator//x.denominator)
def ratio(x):
    return dict(numerator=x.numerator,denominator=x.denominator,upper_ppm=ceil_fraction(x*10**6))
def endpoint(a,p,q,high):
    # Evaluate one corner of the parameter rectangle.
    low,top,bl,bh,gl,gh,r,s,t,u,v=a
    assert low<=top and bl<=bh and gl<=gh and min(r,s,t,u,v)>=0
    f=max if high else min
    err=r*abs(p)+s*abs(q)+t*p*p+u*abs(p*q)+v*q*q
    return f(low,top)+f(bl*p,bh*p)+f(gl*q,gh*q)+(err if high else -err)
def check(path):
    a=read(path)
    hashes=a['inputs_sha256']
    assert hashes[ref.name]==digest(ref)
    assert a['model_denominator']==D
    scene=a['scene']
    if scene['N']==24:
        z=e['fits'][1]
        shift=[10*v for v in z['h']]
        skyidx=589
    else:
        source=second/'lensing-joint-refit.json' if 'lensing-joint-refit.json' in hashes else fourth/'wide/trial1.json'
        assert hashes[source.name]==digest(source)
        z=read(source)['scene']
        shift=z['systematic_h']
        skyidx=913
    vals=dict(z['x_nonzero'])
    assert len(vals)==len(z['x_nonzero'])
    sky=vals.pop(skyidx)
    assert sky==scene['sky'] and sky>=-150000000
    assert all(0<=k<skyidx and v>=0 for k,v in vals.items())
    assert scene['amplitude_sum']==sum(vals.values())<=32*W
    check_sys=max(F(abs(t),10*r) for t,r in zip(shift,m['systematic_floor'],strict=True))
    assert check_sys<=1 and ratio(check_sys)==scene['systematic']
    assert len(scene['source'])==6680 and len(scene['foreground'])==2
    verdicts=[]
    totals=dict(dual_tests=0,checked_columns=0,fit_tests=0,checked_rows=0,failed_duals=0,failed_fits=0)
    for test in a['tests']:
        b,g=test['half_width_micro']
        assert 0<=b<=a['max_half_width_micro'][0] and 0<=g<=a['max_half_width_micro'][1]
        corners=[(-b,-g),(-b,g),(b,-g),(b,g)]
        track=[[] for _ in range(6688)]
        for p,q in corners:
            pixels=[(endpoint(row,p,q,False),endpoint(row,p,q,True)) for row in scene['source']]
            for k,limits in enumerate(pixels):
                track[k].append(limits)
            for k,(i,j) in enumerate(edges):
                track[6680+k].append((pixels[i][0]-pixels[j][1],pixels[i][1]-pixels[j][0]))
        source=[(min(z[0] for z in row),max(z[1] for z in row)) for row in track]
        for mode,res in enumerate(test['foreground']):
            upper=[]
            for d,expect in zip(a['exclusions'],res['exclusion'],strict=True):
                budget=d['budget']
                assert budget['w_sum']==sum(w for i,j,w in d['direct_weights'])<=0
                assert budget['sky']==ceil_fraction(F(-15000000*budget['w_sum'],W))
                value=[max(endpoint(row,p,q,True) for p,q in corners) for row in d['source']]
                value.extend(h for l,h in d['foreground'][mode])
                assert len(value)==797
                rounded=[ceil_fraction(F(v*U,D)) for v in value]
                peak=max([0]+rounded)
                col=rounded.index(peak) if peak else None
                raw=budget['signal']-sum(budget[key] for key in ['stat','systematic','sky'])
                gap=raw-32*peak-1
                assert expect==dict(peak=peak,column=col,gap=gap)
                totals['dual_tests']+=1
                totals['checked_columns']+=797
                totals['failed_duals']+=int(gap<=0)
                upper.append(gap)
            fg=scene['foreground'][mode]
            assert len(fg)==6680
            both=[((l+x)*W+(sky+t)*D,(h+y)*W+(sky+t)*D)
                  for (l,h),(x,y),t in zip(source[:6680],fg,shift,strict=True)]
            for k,(i,j) in enumerate(edges):
                l,h=source[6680+k]
                both.append(((l+fg[i][0]-fg[j][1])*W+(shift[i]-shift[j])*D,
                             (h+fg[i][1]-fg[j][0])*W+(shift[i]-shift[j])*D))
            slack=[]
            worst=[]
            for (l,h),x,y,r in zip(both,m['data_lo'],m['data_hi'],m['radii'],strict=True):
                assert l<=h
                left=l-10*D*(y-r)
                right=10*D*(x+r)-h
                slack.append(min(left,right))
                worst.append(1-F(min(left,right),10*D*r))
            index=worst.index(max(worst))
            bad=[k for k,v in enumerate(slack) if v<0]
            assert res['fit']==dict(checked=6688,largest_statistical=ratio(worst[index]),
                                    worst_row=index,minimum_slack=min(slack),minimum_row=slack.index(min(slack)),
                                    slack_denominator=D*W,failed_rows=bad)
            totals['fit_tests']+=1
            totals['checked_rows']+=len(both)
            totals['failed_fits']+=int(bool(bad))
            verdicts.append([b,g,mode,upper,ceil_fraction(worst[index]*10**6),len(bad)])
    return dict(record=path.name,sha256=digest(path),totals=totals,results=verdicts)

rows=[check(Path(s)) for s in sys.argv[3:]]
assert rows
result=dict(scope='Separate integer replay of stored optical bounds. Each signed slope is evaluated at all four parameter corners. No angular function or integration bound is rederived. Failed tests are retained.',
            columns=['b_half_width','gamma_half_width','foreground','gaps_nano','statistical_ceiling_ppm','failed_fit_rows'],
            source_sha256=digest(Path(__file__)),input_sha256=digest(ref),records=rows)
with target.open('x') as f:
    json.dump(result,f,indent=2)
    f.write('\n')
for row in rows:
    print(row['record'],row['totals'])
