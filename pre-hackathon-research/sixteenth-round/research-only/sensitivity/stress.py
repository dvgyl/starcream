"""Evaluate perturbation bounds from the archived certificates."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from math import floor,ceil
import gzip,json,os,struct,zlib
if not __debug__:raise RuntimeError('Enable assertions.')
HERE=Path(__file__).resolve().parent
CACHE=HERE/'records'
ROOT=Path(os.environ['ROOT'])
D=10**12
def low(q):return floor(q*D)
def high(q):return ceil(q*D)
def get(name):return json.loads((CACHE/name).read_text())
def checked(path,digest):
    b=path.read_bytes()
    assert sha256(b).hexdigest()==digest
    return b
direct=get('nominal.json')
positive=get('positive.json')
coupled=get('all_rows.json')
strong=get('minimum-checked.json')
small=get('minimum.json')
assert direct['inputs']==positive['inputs']==coupled['inputs']==strong['inputs']
assert direct['denominator']==positive['denominator']==coupled['denominator']==strong['denominator']==D
assert checked(CACHE/'minimum.json',strong['witness_digest'])
assert checked(CACHE/'quad.json',direct['files']['quad.json'])
def measurement():
    path='pre-hackathon-research/second-round/records/lensing-extended-aperture.json'
    ext=json.loads(checked(ROOT/path,direct['inputs'][path]))
    m=ext['measurements'];n=len(m['offsets'])
    assert n==6680
    upper=[];tight=[]
    for i,(y,x) in enumerate(m['offsets']):
        a=F(m['data_hi'][i],10**9)+F('.015')
        b=F(m['radii'][i]+m['systematic_floor'][i]+1,10**9)
        u=F('.400') if y*y+x*x<=16 else F('.185')
        upper.append(a+b);tight.append(a+min(u,b))
    assert min(upper)>0 and min(tight)>0
    return m,upper,tight
m,U,U5=measurement()
def kernel():
    name='datasets/cowls/M25/COSJ100018+022138/F277W/psf_71x71.fits'
    raw=checked(ROOT/name,direct['inputs'][name])
    header={raw[i:i+8].strip():raw[i+10:i+30].strip() for i in range(0,2880,80)}
    assert [header[a] for a in (b'SIMPLE',b'BITPIX',b'NAXIS',b'NAXIS1',b'NAXIS2')]==[b'T',b'-64',b'2',b'71',b'71']
    assert b'BSCALE' not in header and b'BZERO' not in header and b'END' in header
    psf=list(map(F,struct.unpack_from('>5041d',raw,2880)))
    pos=sum(max(x,0) for x in psf)
    total=sum(psf)
    assert total>0 and sum(x<0 for x in psf)==349
    return [max(x,F(0))/pos for x in psf],(pos-total)/total
P,eta=kernel()
def central():
    b=zlib.decompress((CACHE/'means.bin.zlib').read_bytes())
    assert sha256(b).hexdigest()==direct['mean_field_sha256']==coupled['foreground_hash']
    assert len(b)==171*171*13*2*2*8
    def get_lower(i,j):
        p=((85+i)*171+85+j)*52*8
        return F(min(struct.unpack_from('>52q',b,p)[::2]),2**30)
    fields={(i,j):get_lower(i,j) for i in range(-2,3) for j in range(-2,3)}
    selected=[6667,6668,6672,6662,6666,6673]
    anchors={}
    for k in selected:
        i,j=m['offsets'][k]
        g=sum(z*P[71*(35+i-a)+35+j-b] for (a,b),z in fields.items())
        assert g>eta
        anchors[k]=g
    return anchors
anchors=central()
def row(weights,den,gap,neg):
    w={i:F(x,den) for i,x in weights}
    assert len(w)==len(weights) and sum(w.values())<=0 and gap>0 and neg>=0
    return w,gap,neg
def groups():
    rows=[]
    for a,b in zip(get('quad.json'),direct['zero_only'],strict=True):
        rows.append(row(a['w'],D,F(b['gap_lower'],D),F(-max(b['maximum_foreground_upper']),D)))
    yield 'nominal',rows,U,list(anchors)[:4]
    for key,name in [('primary','primary'),('proofs','extra')]:
        rows=[]
        for a,b in zip(small[key],strong['lower'][name],strict=True):
            r=a['w'] if key=='primary' else a
            rows.append(row(r,D,F(b['gap_lower'],D),F(-max(b['maximum_fg_upper']),D)))
        available=list(anchors) if key=='primary' else list(anchors)[:3]
        assert set(available).isdisjoint(coupled['profiles']['zero3']['omitted'])
        yield 'combined_'+name,rows,U5,available

def relative(rows,upper):
    def one(w,gap,neg):
        cost=sum(-v*upper[i] for i,v in w.items() if v<0)
        assert cost>0
        return gap/(gap+2*cost)
    return min(one(*r) for r in rows)
def lower(rows,upper,available,loss):
    def one(w,gap,neg):
        norm=sum(map(abs,w.values()))
        pos=sum(max(F(0),z) for z in w.values())
        def at(i):
            z=upper[i];g=anchors[i]-loss
            return ((g*gap+z*neg)/(gap+z*norm),
                    (g*gap+z*neg)/(g*gap+z*(pos+neg)))
        costs=[at(i) for i in available]
        free=min(v[0] for v in costs)
        free_halo=min(v[1] for v in costs)
        return (free,(gap/32+neg)/norm,free_halo,(gap/32+neg)/(pos+neg))
    result=list(zip(*[one(*r) for r in rows],strict=True))
    return dict(zip(('uncapped','cap32','uncapped_halo','cap32_halo'),[low(min(v)) for v in result],strict=True))
def signed_relative(rows,upper,available=None,outer=None):
    data=[]
    for w,gap,neg in rows:
        n=sum(-v*upper[i] for i,v in w.items() if v<0)
        data.append((gap,n,sum(map(abs,w.values())),sum(w.values())))
    if outer is None:outer=[F(0)]*len(rows)
    def ok(r):
        if available is None:amp=F(32)
        else:
            g=[(1-r)*(anchors[i]-eta)-2*r*eta for i in available]
            if min(g)<=0:return False
            amp=max(upper[i]/v for i,v in zip(available,g,strict=True))
        term=2*r*eta*amp
        return all((1-r)*a>2*r*n+term*(norm-r*w)+o
                   for (a,n,norm,w),o in zip(data,outer,strict=True))
    lo,hi=0,D
    assert ok(F(0))
    while hi-lo>1:
        mid=(lo+hi)//2
        if ok(F(mid,D)):lo=mid
        else:hi=mid
    return lo

def shape(z):
    q=F('.46839')
    return dict(centre_arcsec=low(z*q*F('.02')/F('.607')),
        log_width_or_axis_ratio=low(z/F('.736')),
        rotation_radians=low(z/(F('.368')*(1/q-q))))
def zero():
    result={}
    for name,rows,upper,sites in groups():
        result[name]=dict(sites=sites,relative=low(relative(rows,upper)),
            signed_relative=signed_relative(rows,upper,sites),signed_relative_cap32=signed_relative(rows,upper),
            clipped=lower(rows,upper,sites,F(0)),signed=lower(rows,upper,sites,eta))
    return result

def patches():
    result={}
    for name in ('compact','larger'):
        c=get(name+'.checked.json')
        assert c['inputs']==direct['inputs']
        raw=json.loads(gzip.decompress(checked(CACHE/(name+'.json.gz'),c['digest'])))
        assert raw['denominator']==10**14 and c['denominator']==D
        signed=[];clipped=[];rows=[];outer=[]
        for family,tests in zip(raw['family'],c['result']['tests'],strict=True):
            for weights,t in zip(family,tests['tests'],strict=True):
                rec=t['nominal']
                gap=F(rec['clipped_reserve_lower'],D)
                r=row(weights,raw['denominator'],gap,F(0));rows.append(r)
                norm=sum(map(abs,r[0].values()))
                charge=F(t['outer_charge_upper'],D)*F(32,100000)
                outer.append(charge)
                signed.append((gap-charge)/(32*norm))
                clipped.append(gap/(32*norm))
        result[name]=dict(uncapped_relative=low(relative(rows,U)),
            signed_relative_cap32=signed_relative(rows,U,None,outer),
            cap32_signed=low(min(signed)),cap32_clipped=low(min(clipped)),
            radius_millionths=c['result']['geometry']['radius_millionths'])
    return result

def upper():
    out={}
    for name,z in coupled['profiles'].items():
        check=z['runs'][0]['rounded']
        se=F(check['direct']['slack_lower'],D)
        ss=F(check['systematic']['slack_lower'],D)
        sd=F(check['difference']['slack_lower'],D)
        assert sd>=2*se>0 and ss>0
        zone=(1-F(check['two_zone_ratio_upper'],D))*F('.185')
        fixed=se;adaptive=se+ss
        if name in ('positive99','zero5'):
            assert zone>0
            fixed=min(zone,fixed);adaptive=min(zone,adaptive)
        if name.startswith('zero'):
            fits=direct['sky_fits'] if name=='zero3' else strong['upper']['cases']
            assert z['endpoint_vectors']==[r['foreground_and_sky' if name=='zero3' else 'foreground_plus_sky'] for r in fits]
            amp=F(max(sum(x[:-1]) for x in z['endpoint_vectors']),coupled['scene_denominator'])
            height=F(max(r['height_upper'] for r in fits),D)
        else:
            scale=F('.99') if name=='positive99' else F(1)
            amp=scale*F(sum(positive['amplitudes'][576:589]),positive['amplitude_denominator'])
            height=scale*F(positive['height_upper'],D)
        assert 0<height<=32 and 0<amp<=32
        def limits(budget):
            return dict(signal=low(budget),psf=low(budget/height),
                foreground_positive=low(budget/amp),
                foreground_signed=low(budget/((1+2*eta)*amp)),
                shape=shape(budget/((1+2*eta)*amp)),
                relative_signed=low(budget/(max(U)+2*eta*height)),
                relative_positive=low(budget/max(U)))
        out[name]=dict(height_upper=high(height),amplitude_upper=high(amp),
            fixed=limits(fixed),adaptive=limits(adaptive))
    return out
def run():
    sites=[dict(index=k,offset=m['offsets'][k],measured_upper=high(U[k]),combined_upper=high(U5[k]),
                positive_floor=low(g),signed_floor=low(g-eta)) for k,g in anchors.items()]
    return dict(denominator=D,eta_upper=high(eta),central=sites,zero=zero(),patches=patches(),upper=upper())
if __name__=='__main__':
    result=run()
    text=json.dumps(result,sort_keys=True,indent=2)+'\n'
    path=HERE/'bounds.json'
    if path.exists():assert path.read_text()==text
    else:path.write_text(text)
    print(text)
