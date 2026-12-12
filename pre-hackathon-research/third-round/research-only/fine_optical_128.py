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
import subprocess
import tempfile
fast = r"""
#include <math.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
typedef __int128 I;
typedef int64_t L;
#define R ((L)1<<44)
#define SCALE ((L)6000000)
typedef struct {L c, s, t;} Coord;

Coord axis(double c, double a, double b) {
    L u=floor(a*R),v=floor(b*R),p=floor(c*R);
    // Truncation at the centre costs at most one unit. The ray coefficient
    // errors cost 115*3/6 = 57.5 more. Use 59 units of reserve.
    L ctr=(115*((I)p*1000000+(I)u*1200000-(I)v*178000))/SCALE + 27*R/2;
    // The slopes below are converted to node units for one millionth of
    // parameter change. A positive integer ceiling encloses both directions.
    L s=(115*(llabs(u)+llabs(v))+SCALE-1)/SCALE;
    L t=(115*(llabs(u)+2*llabs(v))+SCALE-1)/SCALE;
    Coord out={ctr,s,t};
    return out;
}
L height(L e,L r,int sign) {
    L dis=llabs(e);
    if (sign>0) dis = dis>r ? dis-r : 0;
    else dis += r;
    return dis < R ? R-dis : 0;
}
int main(void) {
    int n,num;
    double cy,cx,oy,ox,g2,C,H,q,f,fac;
    if (scanf("%d%d%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf",&n,&num,&cy,&cx,&oy,&ox,&g2,&C,&H,&q,&f,&fac)!=12) return 1;
    if (n<2 || n>128 || num<1) return 2;
    for (int k=0;k<num;k++) {
        int i,j,sign[2];
        if (scanf("%d%d%d%d",&i,&j,&sign[0],&sign[1])!=4) return 3;
        if (abs(i)>85 || abs(j)>85) return 4;
        I inc[4][784]={{0}};
        for (int a=0;a<n;a++) {
            double y=(i+(a+.5)/n-.5)*.06-oy, dy=y-cy;
            for (int b=0;b<n;b++) {
                double x=(j+(b+.5)/n-.5)*.06-ox, dx=x-cx;
                double u=C*dx+H*dy,v=C*dy-H*dx;
                double d=sqrt(q*q*u*u+v*v+1e-8);
                double du=fac*atan(f*u/d),dv=fac*atanh(f*v/d);
                Coord Y=axis(y-g2*dx,-C*dv-H*du,dy);
                if (Y.c+59+20*Y.t<=-R || Y.c-59-20*Y.t>=28*R) continue;
                Coord X=axis(x-g2*dy,-C*du+H*dv,-dx);
                if (X.c+59+20*X.t<=-R || X.c-59-20*X.t>=28*R) continue;
                for (int m=0; m<4; m++) {
                    const int w=sign[m&1];
                    if (!w) continue;
                    L wy=59+(m==0 ? 0 : m==1 ? Y.s : m==2 ? 20*Y.t : 2*Y.t);
                    L wx=59+(m==0 ? 0 : m==1 ? X.s : m==2 ? 20*X.t : 2*X.t);
                    // When the lower endpoint is negative, node 0 is first.
                    int row=Y.c-wy<0 ? 0 : (Y.c-wy)/R;
                    int col=X.c-wx<0 ? 0 : (X.c-wx)/R;
                    for (int r=row;r<28 && r*R<Y.c+wy+R;r++) {
                        L h=height(Y.c-r*R,wy,w);
                        for (int l=col;l<28 && l*R<X.c+wx+R;l++)
                            inc[m][28*r+l]+=(I)h*height(X.c-l*R,wx,w);
                    }
                }
            }
        }
        for (int m=0;m<4;m++)
            for (int l=0;l<784;l++)
                if (inc[m][l]) printf("%d %d %d %llu %llu\n",k,m,l,(unsigned long long)(inc[m][l]>>64),(unsigned long long)inc[m][l]);
    }
    if (fflush(stdout) || ferror(stdout)) return 5;
    return 0;
}
"""
def typed(n):
    # Send the exact binary64 constants as hexadecimal strings.
    lines = [str(n)+' '+str(len(back))+' '+' '.join(v.hex() for v in (cy,cx,oy,ox,g2,C,H,ratio,f,fac))]
    for (i,j),(w,v) in back.items():
        lines.append(f'{i} {j} {(w>0)-(w<0)} {(v>0)-(v<0)}')
    return '\n'.join(lines)+'\n'

assert all(abs(x)<6 for x in (cy,cx,oy,ox,g2,C,H,ratio,f,fac))
assert ratio>0.55 and f<0.84 and 0<fac<1
assert all(abs(k)<=85 for p in back for k in p)
assert all(0<v<2**63 for v in (115*18*2**44+6000000,((6+5*2+6)*20+15)*2**44))
boxes = [(0,0),(1,1),(20,40),(2,4)]
import copy
results=results+copy.deepcopy(results)
for r,(w,h) in zip(results,boxes):
    r['box_micro']=[1200000-w,1200000+w,-178000-h,-178000+h]
with tempfile.TemporaryDirectory() as folder:
    binary=Path(folder)/'optics'
    subprocess.run(['cc','-std=c11','-O3','-ffp-contract=off','-x','c','-','-o',binary,'-lm'],input=fast,text=True,check=True)
    for level,n in enumerate([2,4,8,16,32,64,128]):
        records_out=[[0]*784 for _ in boxes]
        seq=list(back.values())
        raw=subprocess.check_output([binary],input=typed(n),text=True)
        for line in raw.splitlines():
            i,m,l,a,b=map(int,line.split())
            assert 0<=i<len(seq) and 0<=m<4 and 0<=l<784 and 0<=b<2**64 and 0<=a and (a*2**64+b)<=n*n*2**88
            records_out[m][l]+=seq[i][m%2]*(a*2**64+b)
        for m,z in enumerate(records_out):
            t=m%2
            cols=[math.ceil(Q(x*unit,ksum*scale*n*n*2**88)) for x in z]+fg[t]
            peak=max(0,max(cols))
            d=results[m]['budget']
            margin=d['signal']-d['stat']-d['systematic']-d['sky']-32*peak-1
            results[m]['levels'].append(dict(samples_per_axis=n,projection_upper=cols,max_column=peak,margin=margin))
            print(n,m,peak,margin,flush=True)
result=dict(source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),inputs_sha256=hashed,results=results,
    scope='N=28 optical upper bounds for four lens domains. Use fixed binary64 samples and the original detector radii. Margins and projections are in units 10^-9. Weights divide by 10^10. The optical model is discrete.',
    method=['Compile the enclosed C11 program with signed 128-bit integer support, binary64 double and no multiply-add contraction. Use the original inputs, parameters and midpoint positions. The C code computes each squared-grid sum for each pre-kernel pixel and sign. Python computes its exact projection.',
            'Round each affine slope and intercept down to 44 fractional bits. At the central parameters use integer truncation towards zero. The total node position error is less than (1+115*3/6) units on that grid. Add 59 units to the radius. Compute the slope contribution with integer ceilings. Take the extreme tent heights on each interval.',
            'All input pixel offsets are at most 85. The absolute angular offsets are below 6. The axis ratio exceeds 0.55, f is less than 0.84 and the deflection prefactor is below 1. The unrotated angular deflections are bounded by pi/2 and atanh(0.84), so the rotated components have magnitude below 5. The 64-bit slope numerators are below 115*18*2^44. Position numerators use 128-bit integers. Each sum of products is at most 128^2*2^88 = 2^102.',
            'Round each Gaussian sample on a 54-bit grid. Include all signed PSF entries with their exact binary64 values. Each strictly positive margin excludes an allowed model. Nonpositive margins leave that test open.'])
with Path(sys.argv[2]).open('x') as file:
    json.dump(result,file,indent=2)
    file.write('\n')
