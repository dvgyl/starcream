"""Independent N=28 folded-kernel exclusion calculation. Use Python 3.12 with Astropy.

Arguments are the Starcream research root and an optional new JSON result path.
Only the open F277W files are used. The stored statistical radii are inputs.
No project implementation is imported. All reported signal numbers use 10^-9.
"""
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import math
import sys
from astropy.io import fits

if not __debug__:
    raise RuntimeError('Keep assertions enabled.')
root = Path(sys.argv[1]).resolve()
records = root / 'pre-hackathon-research/second-round/records'
base = root / 'datasets/cowls/M25/COSJ100018+022138/F277W'
hashed = {}

def ingest(path):
    hashed[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    return json.loads(path.read_text())

extended = ingest(records / 'lensing-extended-aperture.json')
data = extended['measurements']
sources = [ingest(records / ('lensing-common-rays-' + tag + '-16.json')) for tag in ('exact', 'four')]
def array(name):
    path = base / (name + '.fits')
    hashed[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    assert hashed[path.name] == extended['raw_sha256']['F277W/' + path.name]
    return fits.getdata(path).astype(float).tolist()

obs = array('data')
kernel = array('psf_71x71')
assert len(obs) == 209 and len(kernel) == 71
offset = {tuple(v): k for k, v in enumerate(data['offsets'])}
assert len(offset) == 6680 and len(data['radii']) == 6688
assert extended['pairs'] == [[33,34],[34,35],[57,58],[68,69],[81,82],[71,72],[104,105],[105,106]]

# Integers on the exact common dyadic grid for the signed PSF.
den = max(f.as_integer_ratio()[1] for row in kernel for f in row)
psf = [(35-i,35-j,int(f*den)) for i,row in enumerate(kernel) for j,f in enumerate(row) if f]
ksum = sum(w for i,j,w in psf)
assert ksum > 0 and sum(w<0 for i,j,w in psf) == 349
scale = 10**10
unit = 10**9
back = defaultdict(lambda:[0,0])
results = []
for task, given in enumerate(sources):
    assert given['extended_sha256'] == hashed['lensing-extended-aperture.json']
    assert given['box_micro'] == [1200000-task,1200000+task,-178000-task,-178000+task]
    witness = given['witness']
    assert (witness['cap'],witness['free'],witness['N']) == (32,False,28)
    direct = {(i,j):w for i,j,w in witness['w']}
    assert len(direct) == len(witness['w']) and all(type(w) is int for w in direct.values())
    assert sorted([i,j] for i,j in direct if offset[i,j]>=588) == given['new_offsets']
    assert len(given['new_offsets']) == (11,4)[task]
    folded = defaultdict(int,direct)
    stats = sum(abs(w)*data['radii'][offset[p]] for p,w in direct.items())
    for k,(w,(i,j)) in enumerate(zip(witness['w8'],extended['pairs'],strict=True)):
        assert type(w) is int
        stats += abs(w)*data['radii'][6680+k]
        folded[tuple(data['offsets'][i])] += w
        folded[tuple(data['offsets'][j])] -= w
    signal = Q()
    err = Q()
    for (i,j),w in folded.items():
        if w == 0:
            continue
        y,x = i+104,j+104
        d = Q(obs[y][x])
        grad = max(abs(d-Q(obs[y+u][x+v])) for u,v in [(1,0),(-1,0),(0,1),(0,-1)])
        signal += d*w
        err += abs(w)*(Q(2,25)+grad/10)
        for u,v,k in psf:
            back[i+u,j+v][task] += w*k
    wsum = sum(folded.values())
    assert wsum == sum(direct.values()) <= 0
    budget = dict(w_sum=wsum,signal=math.floor(signal*unit/scale),stat=math.ceil(Q(stats,scale)),
                  systematic=math.ceil(err*unit/scale),sky=math.ceil(Q(-15000000*wsum,scale)))
    for level in given['levels']:
        assert all(level['projection'][k] == v for k,v in budget.items())
    assert sum(v[task] for v in back.values()) == wsum*ksum
    results.append(dict(extra_pixels=given['new_offsets'],box_micro=given['box_micro'],budget=budget,
                        folded_weight_norm=sum(map(abs,folded.values())),levels=[]))
print('Admitted detector budgets and signed kernels.',len(back),'input positions',flush=True)

# Start a new fixed-point calculation after evaluating the stipulated scalar
# binary64 functions. Enclose each affine coefficient by floor(S*x) and its
# successor. Each error has magnitude <= 1/S in native coordinates.
S = 1 << 54
million = 10**6
D = 6*million*S
shift = 27*D//2
bot,top = -D,28*D
cy,cx,e0,e1,_,_,g2,oy,ox = extended['parameters']
assert [cy,cx,e0,e1,g2,oy,ox] == [-0.029,0.08,0.128,-0.253,0.02095511620674982,-0.0320002439118,-0.01593327260276]
ell = math.hypot(e0,e1)
ratio = (1-ell)/(1+ell)
f = math.sqrt(1-ratio*ratio)
phi = math.atan2(e0,e1)*0.5
C,H = math.cos(phi),math.sin(phi)
fac = 2*ratio/((1+ratio)*f)
def axis(c,a,h):
    p = math.floor(c*S)
    u = math.floor(a*S)
    v = math.floor(h*S)
    # The centre and half-width use the affine map on the two parameter axes.
    # Both boxes satisfy 1+abs(b)+abs(gamma_1) < 3. Reserve three errors.
    center = 115*(p*million+1200000*u-178000*v)+shift
    return center,115*(abs(u)+abs(v))

pad = 115*3*million
def basis(center,radius,positive):
    # For one tent with peak at k, its height is 1 minus the distance to k,
    # clipped at zero. Its distance can vary by no more than the axis radius.
    result = []
    for k in range(max(0,(center-radius)//D), min(28,(center+radius)//D+2)):
        delta = abs(center-k*D)
        height = D - (max(0,delta-radius) if positive else delta+radius)
        if height > 0:
            result.append((k,height))
    return result

def source(n):
    out = [[0]*784 for _ in sources]
    sub = [(k+0.5)/n-0.5 for k in range(n)]
    for (i,j),weights in back.items():
        for p in sub:
            y = (i+p)*0.06-oy
            dy = y-cy
            for r in sub:
                x = (j+r)*0.06-ox
                dx = x-cx
                u = C*dx+H*dy
                v = C*dy-H*dx
                norm = math.sqrt(ratio*ratio*u*u+v*v+1e-8)
                du = fac*math.atan(f*u/norm)
                dv = fac*math.atanh(f*v/norm)
                yy,sy = axis(y-g2*dx,-C*dv-H*du,dy)
                if yy+sy+pad<=bot or yy-sy-pad>=top:
                    continue
                xx,sx = axis(x-g2*dy,-C*du+H*dv,-dx)
                if xx+sx+pad<=bot or xx-sx-pad>=top:
                    continue
                for t,w in enumerate(weights):
                    if not w:
                        continue
                    rows = basis(yy,pad+t*sy,w>0)
                    cols = basis(xx,pad+t*sx,w>0)
                    for a,s in rows:
                        for b,z in cols:
                            out[t][28*a+b] += w*s*z
    return [[math.ceil(Q(x*unit,ksum*scale*n*n*D*D)) for x in row] for row in out]

def foreground():
    out = [[0]*13 for _ in sources]
    ca,sa = math.cos(1.46573),math.sin(1.46573)
    for (i,j),weights in back.items():
        rr = []
        for a in range(-2,3):
            y = 0.06*(i+a/5)+0.0076
            for b in range(-2,3):
                x = 0.06*(j+b/5)+0.0146
                rr.append((x*ca-y*sa)**2+((x*sa+y*ca)/0.46839)**2)
        for m in range(13):
            sigma = 0.02*300**(m/12)
            val = sum(math.floor(S*math.exp(-0.5*r2/(sigma*sigma))) for r2 in rr)
            for t,w in enumerate(weights):
                out[t][m] += w*(val+(25 if w>0 else 0))
    return [[math.ceil(Q(x*unit,ksum*scale*S*25)) for x in row] for row in out]

fg = foreground()
for level,n in enumerate([2,4,8,16,32]):
    for t,columns in enumerate(source(n)):
        columns.extend(fg[t])
        assert len(columns) == 797
        d = results[t]['budget']
        peak = max(0,max(columns))
        margin = d['signal']-d['stat']-d['systematic']-d['sky']-32*peak-1
        check = dict(samples_per_axis=n,projection_upper=columns,max_column=peak,margin=margin)
        if n<32:
            old = sources[t]['levels'][level]
            assert old['samples_per_axis']==n
            other = old['projection']
            diffs = [a-b for a,b in zip(columns,other['projection_upper'],strict=True)]
            check.update(equal=diffs.count(0),smaller=sum(v<0 for v in diffs),
                         larger=sum(v>0 for v in diffs),range_new_minus_old=[min(diffs),max(diffs)],
                         margin_change=margin-other['margin'])
        results[t]['levels'].append(check)
        print(t,n,{k:v for k,v in check.items() if k!='projection_upper'},flush=True)

result = dict(scope='Independent pre-event N=28 discrete optical exclusion for both common detector weight sets. Detector radii are the declared input. No probability, physical or continuum claim.',
    source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),inputs_sha256=hashed,
    units='Divide detector weights by 10^10 and the projected signals, costs and gaps by 10^9. Parameter boxes use millionths.',
    method=['Use raw F277W data and the signed kernel. Rebuild folded measurement weights, systematic cost and sky term. Use the original statistical radii and row ordering. Compare the numeric budgets to the archived data.',
            'Compute the scalar binary64 affine samples. Round each down to a multiple of 2^-54. Use the resulting central coordinate and a half-width from the absolute slopes times box radii. Include three times 2^-54 for rounding, since 1+abs(b)+abs(gamma1)<3. Scale to node coordinates by 115/6.',
            'Enclose every nonnegative tent at each ray. Apply the sign of the folded kernel weight before summing exact products. Enclose foreground samples on the same 54-bit grid. Round up only after a complete projected sum.',
            'Compare all 797 columns to each earlier record. The last 32 by 32 sampling is new. Strictly positive margins exclude all scenes in the respective range. Nonpositive margins would leave the test open.'],
    results=results)
if len(sys.argv)>2:
    with Path(sys.argv[2]).open('x') as file:
        json.dump(result,file,indent=2)
        file.write('\n')
else:
    print(json.dumps(result))
