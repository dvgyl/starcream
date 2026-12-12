"""Check the fixed 24-node amplitude vector for the full range of sky levels."""
import sys,gzip
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from inputs import *
from nominal import ZONE,lo,hi
from math import floor,ceil
if not __debug__:raise RuntimeError('Enable assertions.')
HERE=Path(__file__).resolve().parent
FIVE=LAB/'fifth-round'/'records'
W=10**10
SKY=F('.015')
D=1<<60
DIGEST={'area-near.json':'6c47fa543d5b7adc539f7c66589ac5f963a15e0288d9d639892a40b3ac33629b',
 'midpoint-near.json':'bd30edd3a5df1d66d61cac40367757aa7afe9d633842a4778fe90e1fbc7e0cf5'}
def rowbounds(row):
    assert len(row)==11 and all(type(x)==int for x in row)
    assert all(row[i]<=row[i+1] for i in (0,2,4)) and min(row[6:])>=0
    h=2000
    err=h*(max(-row[2],row[3])+max(-row[4],row[5])+row[6]+row[7])+h*h*sum(row[8:])
    return row[0]-err,row[1]+err
def subtract(a,b):
    return [v-b[k^1] if k<6 else v+b[k] for k,v in enumerate(a)]
def bounds(midrows):
    versions=[]
    for name,digest in DIGEST.items():
        path=FIVE/name
        assert L['digest'](path)==digest
        a=json.loads(path.read_text())
        assert a['centre_micro']==[403560,-177800] and a['max_half_width_micro']==[2000,2000]
        assert a['core_radius_arcsec']==['0','0.0001']
        assert a['inputs_sha256']['lensing-extended-aperture.json']==L['REC_HASH']
        versions.append(a)
    area,mid=versions
    assert area['model_denominator']==D and mid['inputs_sha256']['area-near.json']==DIGEST['area-near.json']
    assert [level['side'] for level in mid['levels']]==[2,4,8,16,32,64,128]
    assert len(midrows)==7
    for lev,rows in zip(mid['levels'],midrows,strict=True):
        allrows=rows+[subtract(rows[i],rows[j]) for i,j in pairs]
        assert sha256(json.dumps(allrows,separators=(',',':')).encode()).hexdigest()==lev['source_integer_rows_sha256']
    ext=json.loads((R/L['RECORD']).read_text())
    original,=[v for v in ext['fits'] if v['name']=='near']
    assert original['N']==24 and original['x_denominator']==W
    x=L['sparse'](original['x_nonzero'],590)
    assert 0<=min(x[:-1]) and 0<max(x[:576]) and sum(x[:-1])<=32*W
    for z in (area['scene'],mid):
        assert z['N']==24 and z['amplitude_sum']==sum(x[:-1]) and z['sky']==x[-1]
    height=F(max(x[:576])+sum(x[576:589]),W)
    pos=sum(np.maximum(K,0).flat)
    eta=F(pos-total,total)
    assert sum(abs(F(v,total)-F(max(v,0),pos)) for v in K.flat)==2*eta
    loss=height*eta
    fields=[area['scene']['source']]+midrows
    fronts=area['scene']['foreground']
    assert len(fronts)==2 and all(len(a)==len(V) for a in fields+fronts)
    low=[];high=[]
    for i in range(len(V)):
        fr=[a[i] for a in fronts]
        assert all(len(x)==2 and all(type(q)==int for q in x) and x[0]<=x[1] for x in fr)
        src=[rowbounds(a[i]) for a in fields]
        low.append(F(min(t[0] for t in src)+min(t[0] for t in fr),D)-loss)
        high.append(F(max(t[1] for t in src)+max(t[1] for t in fr),D)+loss)
    return x,height,loss,low,high,len(fields)*len(fronts)
def interval(low,high,limits):
    """Restrict the scale to [0, 1] before applying the measurement limits."""
    bounds=[F(0),F(1)]
    def le(a,b):
        if a>0:bounds[1]=min(bounds[1],b/a)
        elif a<0:bounds[0]=max(bounds[0],b/a)
        else:assert b>=0
    for a,b,v,limit in zip(low,high,V,limits,strict=True):
        le(b,v+limit-SKY);le(-a,limit-v-SKY)
    return bounds
def adopted():
    r=[F(z-1,10**9) for z in Radii]
    sys=[F(floor(z*10**9),10**9) for z in S]
    return r,sys
def direct(low,high,scale,limits):
    costs=[max(sky1,sky2) for sky1,sky2 in zip(
           [scale*t+SKY-v for t,v in zip(high,V)],
           [v+SKY-scale*t for t,v in zip(low,V)])]
    ratio,index=max((q/b,i) for i,(q,b) in enumerate(zip(costs,limits,strict=True)))
    slack=min(b-q for b,q in zip(limits,costs))
    return dict(max_ratio_upper=hi(ratio),worst_offset=offsets[index],min_slack_lower=lo(slack))
def verify():
    with gzip.open(HERE/'mid.json.gz','rt') as f:midrows=json.load(f)
    x,height,loss,low,high,variants=bounds(midrows)
    assert variants==16
    rr,ss=adopted()
    nom=[a+b for a,b in zip(rr,ss)]
    results=[]
    for limits,name in ((nom,'nominal'),(ZONE,'two_zone')):
        lower,upper=interval(low,high,limits)
        small=direct(low,high,F('.99'),limits)
        assert lower<F('.99')<upper and small['min_slack_lower']>0
        case=dict(rule=name,scale_interval_inward=[hi(lower),lo(upper)],scaled_99_percent=small)
        if name=='nominal':
            case['unscaled']=direct(low,high,F(1),limits)
            assert case['unscaled']['min_slack_lower']>0
        print(name,case,flush=True)
        results.append(case)
    return dict(denominator=10**12,inputs=hashes,optics=DIGEST,amplitudes=x[:-1],amplitude_denominator=W,
        amplitude_sum_numerator=sum(x[:-1]),height_upper=hi(height),kernel_loss_upper=hi(loss),
        sky=['-0.015','0.015'],direct_pixels=len(V),sampling_variants=variants,results=results)
if __name__=='__main__':
    text=json.dumps(verify(),indent=2,sort_keys=True)+'\n'
    path=HERE/'positive.json'
    if path.exists():assert path.read_text()==text
    else:path.write_text(text)
