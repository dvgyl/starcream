"""Check which assumptions the published pressure-band example satisfies.

Recompute band containment, pressure ceilings and endpoint matching. Read the
archived stellar enclosures without integrating the stellar equations again.
"""
from bisect import bisect_left
from csv import DictReader
from fractions import Fraction as Q
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json
import sys
if not __debug__:
    raise RuntimeError("Enable assertions.")
B=10**50
D=2**256
R=Path(sys.argv[1])
E=R/'experiments/attack_qcd_phase_boundary'
files={}
def consume(path):
    raw=path.read_bytes()
    files[str(path.relative_to(R))]=sha256(raw).hexdigest()
    return raw.decode()
def outward(lo,hi,places=12):
    scale=10**places
    def emit(k):
        assert k>=0
        return str(k//scale)+'.'+str(k%scale).zfill(places)
    return [emit(lo*scale//1),emit(-(-hi*scale//1))]

def root(q,k):
    n=q.numerator*B**k//q.denominator
    if k==2:
        w=isqrt(n)
    elif k==3:
        w=2**(n.bit_length()//3+1)
        while True:
            v=(2*w+n//(w*w))//3
            if v>=w:break
            w=v
    else:
        raise ValueError(k)
    assert w**k<=n<(w+1)**k
    return Q(w,B),Q(w+1,B)

model=json.loads(consume(E/'poly_band208.model.json'))
cert=json.loads(consume(E/'poly_band208.certificate.json'))
assert cert['model_sha256']==files[str((E/'poly_band208.model.json').relative_to(R))]
assert cert['x']==model['d'] and all(int(x)>0 for x in cert['x'])
assert model['physical']['parameters']==['soft','1.464','0','269','47.934299587','47.934299596','2.08']
assert model['physical']['pQCD_X']==2 and model['physical']['bits']==256
table=[(Q(r["p_soft"]),Q(r["e_soft"])) for r in DictReader(consume(R/'starcream/qcd/hebeler.csv').splitlines())
       if Q(r['n_over_nsat'])!=Q('.00625')]
(p,e),(q,f)=table[:2]
table.insert(0,(Q(0),e-p*(f-e)/(q-p)))
def pair(a):return [str(a.numerator),str(a.denominator)]
canonical=(json.dumps([[pair(p),pair(e)] for p,e in table],separators=(',',':'))+'\n').encode()
assert sha256(canonical).hexdigest()==model['physical']['crust_sha256']
assert table[0][1]>0
for (p,e),(q,f) in zip(table,table[1:]):
    assert q>p and f-e>=3*(q-p)
    if e>=165:continue
    slope=(f-e)/(q-p)
    offset=e-slope*p
    r=min(q,(165-offset)/slope)
    s=max(p,min(3*offset/slope,r))
    assert s**3<=Q('.0058')**3*(offset+slope*s)**4
    s=max(p,min((3200/slope-offset)/slope,r))
    assert s<=Q('.01')+((offset+slope*s)/80)**2
P0,E0=table[-1]
assert (P0,E0)==(Q("2.163"),Q("167.8"))
assert P0<=Q("3.6") and E0>=Q("165")
sat=Q(".16")
n0=Q("1.1")*sat
n1=Q("1.464")*sat
def soft(n):
    t=n/n0
    return tuple(P0*t*z for z in root(t,2))
pL,pH=soft(n1)
eL,eH=[(E0-2*P0)*(n1/n0)+2*z for z in (pL,pH)]
wL,wH=eL+pL,eH+pH
assert 9*pH<2*wL
def pressure(n,outer):
    if outer:
        lo,hi=soft(n)
        return lo,hi,3*lo/(2*n)
    x=n/n1
    a,b=root(x,3)
    assert x>=1
    return pL+wL*(x*a-1)/4,pH+wH*(x*b-1)/4,wL*a/(3*n1)

raw=[]
for name in ('low','high'):
    raw.append([tuple(map(Q,line.split()[:2])) for line in consume(E/'inputs'/f'eft_{name}.dat').splitlines() if line.strip()])
grid=[a for a,_ in raw[0]]
assert grid==[a for a,_ in raw[1]] and all(a<b for a,b in zip(grid,grid[1:]))
def edge(n,k):
    j=bisect_left(grid,n)
    (a,p),(b,q)=raw[k][j-1:j+1]
    assert a<=n<=b
    return p+(q-p)*(n-a)/(b-a)

stored=json.loads(consume(E/'pressure_band.json'))
left,right=map(Q,stored['first_upper_exit_nsat'])
assert Q('1.583394217440')<=left<right<=Q('1.583394217441')
x,y=left*sat,right*sat
pts=sorted({n0,n1,x}|{z for z in grid if n0<z<x})
for a,b in zip(pts,pts[1:]):
    lo,hi,deriv=pressure(a,a<n1)
    _,finish,_=pressure(b,a<n1)
    assert lo>edge(a,0) and lo+(b-a)*deriv>edge(b,0)
    assert hi<edge(a,1) and finish<edge(b,1)
assert len(pts)-2==stored['checked_full_cells']==388
assert bisect_left(grid,x)==bisect_left(grid,y)
lo,hi,d=pressure(x,False)
assert hi<edge(x,1) and pressure(y,False)[0]>edge(y,1)
assert d>(edge(y,1)-edge(x,1))/(y-x)
assert lo+(y-x)*d>edge(y,0)
assert pressure(y,False)[1]<269

muH=Q(2600)
b=Q("6.47")/muH**3
aL=n1**4/wH**3
aH=n1**4/wL**3
assert 0<aL<aH<b
numL=b*muH**4-wH-4*(3823-pL)
numH=b*muH**4-wL-4*(3823-pH)
sL,sH=numL/(b-aL),numH/(b-aH)
i,j=map(int,model['physical']['switch_mu_fourth_integer_bracket'])
assert (wH/n1)**4 < i < sL < sH < j < muH**4
switch_lo=3823-b*(muH**4-sL)/4
switch_hi=3823-b*(muH**4-sH)/4
assert 269<switch_lo<switch_hi<3823
comparison=[]
for t,threshold in [('1.595',None),('1.61','10.1'),('1.65','11.5')]:
    n=Q(t)*sat
    pl,pu,_=pressure(n,False)
    upper=edge(n,1)
    assert upper<pl<pu<switch_lo
    if threshold is not None:
        assert upper<Q(threshold)<pl
    comparison.append(dict(density=t,pressure=outward(pl,pu),upper_band=outward(upper,upper),single_limit=threshold))

stars={}
for part in ('heavy','left','right','family'):
    packet=json.loads(consume(E/f'poly_band208.{part}.interval.json'))
    assert packet['bits']==256 and packet['model_sha256']==cert['model_sha256']
    box={key:[Q(int(endpoint),D) for endpoint in packet[key]] for key in
         ('central_pressure_dyadic','mass','radius','tidal','radial_surface')}
    assert all(0<lo<=hi for lo,hi in box.values())
    assert box['central_pressure_dyadic'][1]<switch_lo
    stars[part]=box
assert stars['heavy']['central_pressure_dyadic']==[269,269]
assert stars['heavy']['mass'][0]>Q('2.0802590')
assert stars['left']['mass'][1]<Q('1.4')<stars['right']['mass'][0]
assert stars['family']['tidal'][1]<Q('579.951')
for side,value in [('left','47.934299587'),('right','47.934299596')]:
    l,h=stars[side]['central_pressure_dyadic']
    a,b=stars['family']['central_pressure_dyadic']
    assert a<=l<=Q(value)<=h<=b
record=dict(checker_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),files=files,
            scope="Recomputed pressure containment, endpoint matching, crust inequalities and saved interval tests. No new stellar integration.",
            full_cells=388,partial_cells=1,density_exit=outward(left,right),
            polytrope_end_pressure=outward(pL,pH),polytrope_end_energy=outward(eL,eH),
            switch_pressure=outward(switch_lo,switch_hi),comparison=comparison,
            archived={key:{field:outward(a,b) for field,(a,b) in entry.items()} for key,entry in stars.items()})
print(json.dumps(record,indent=1))
