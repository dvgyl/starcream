"""Check the signed F277W response and the outer part of the lens map."""
import argparse
from fractions import Fraction as F
from functools import reduce
from hashlib import sha256
from io import BytesIO
import json
from math import factorial, gcd
from pathlib import Path
import struct

PATH = 'datasets/cowls/M25/COSJ100018+022138/F277W/psf_71x71.fits'
HASH = '8e91eafecf4a8b2967ef7c9588b7e721f7f75bde653b94bb679432cecc9e8c59'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def kernel(root):
    buf = (root / PATH).read_bytes()
    require(sha256(buf).hexdigest() == HASH, 'PSF digest')
    header = [buf[n:n+80].decode('ascii') for n in range(0,2880,80)]
    fields = {s[:8].strip():s[10:].split('/')[0].strip() for s in header[:header.index('END'.ljust(80))]}
    require(fields=={'SIMPLE':'T','BITPIX':'-64','NAXIS':'2','NAXIS1':'71','NAXIS2':'71','EXTEND':'T'}, 'headers')
    values = struct.unpack_from('>5041d',buf,2880)
    from astropy.io import fits
    astro = fits.getdata(BytesIO(buf))
    require(astro.shape==(71,71) and all(u==v for u,v in zip(values,astro.flat,strict=True)), 'FITS decoders')
    return [[F(x) for x in values[i:i+71]] for i in range(0,5041,71)]


def coefs(row):
    d = max(x.denominator for x in row)
    a = [int(x*d) for x in row]
    require(all(x*d==v for x,v in zip(row,a,strict=True)), 'kernel conversion')
    g = reduce(gcd,a)
    return [v//g for v in a]


def evaluate(a,t):
    value=0
    for x in reversed(a):
        value=value*t+x
    return value


def exact_vector(a):
    # Build a strictly positive integer null vector for the 101 by 131 row matrix.
    left,right=F(1,64),F(1)
    require(evaluate(a,left)<0<evaluate(a,right),'root interval')
    for bits in range(1,2049):
        m=(left+right)/2
        if evaluate(a,m)<0:
            left=m
        else:
            right=m
        if bits not in (32,64,128,256,512,1024,2048):
            continue
        u,v=m.numerator,m.denominator
        seed=a[0]**101
        z=[seed*u**(29-k)*v**k for k in range(30)]
        for k in range(30,131):
            value,rem=divmod(-sum(a[h]*z[k-h] for h in range(1,31)),a[0])
            require(rem==0,'recurrence')
            if value<=0:
                break
            z.append(value)
        if len(z)==131:
            d=reduce(gcd,z)
            z=[t//d for t in z]
            require(min(z)>0,'positivity')
            # Use signed column offsets here to check the orientation independently.
            for j in range(-50,51):
                require(sum(a[j-k+15]*z[k+65] for k in range(-65,66) if abs(j-k)<=15)==0, 'null vector')
            return {'bisections':bits,'ratio':str(m),'null_length':len(z),'checked_rows':101,
                    'smallest_entry_bits':min(z).bit_length(),'largest_entry_bits':max(z).bit_length(),
                    'null_sha256':sha256((' '.join(hex(x) for x in z)+'\n').encode()).hexdigest()}
    raise RuntimeError('No positive null vector found.')


def geometry():
    # All decimal inputs here are exact rationals.
    q0,q1=F('.558'),F('.559')
    e2=F('.128')**2+F('.253')**2
    require(((1-q1)/(1+q1))**2<e2<((1-q0)/(1+q0))**2,'axis ratio')
    f0,f1=F('.829'),F('.830')
    require(f0**2<1-q1**2 and 1-q0**2<f1**2,'flattening')
    require(2*q1/((1+q1)*f0)<F('.87'),'deflection factor')
    require(sum(F('2.4')**k/factorial(k) for k in range(9))>(1+f1)/(1-f1),'atanh')
    require(F('.87')*F('1.2')<F('1.05'),'unit deflection bound')
    b=F('.44')
    g=F('.21')
    require(F('.20')**2+F('.025')**2<g**2,'shear')
    require(F('.080')**2+F('.029')**2<F('.086')**2,'centre')
    dy0=F('.0320002439118')+F('.029')
    radius=min(F('.06')*F('33.5')+dy0,F('.06')*F('34.5')-dy0)
    require(radius>2,'far rows')
    lower=(1-g)*2-b*F('1.05')-F('.086')
    require(lower>1,'outside source disk')
    reach=F('1.17')
    gap=(1-g)*reach-2*b*F('1.05')
    require(gap>0,'far separation')
    r=2-reach
    epsilon=F('1e-8')
    derivative=b*2/((1+q0)*r)*(1+epsilon/(q0*r)**2)
    require(derivative<F('.69'),'near separation')
    mesh_gap=min(gap,F('.10')*F('.06')/256)
    require(mesh_gap>F('.000020'),'sample margin')
    return {'b_max':str(b),'abs_gamma1_max':'1/5','abs_gamma2_max':'1/40',
            'detector_radius_lower':str(radius),'source_radius_strict_lower':str(lower),
            'deflection_derivative_upper':str(derivative),'separation_at_reach':str(gap),
            'minimum_mesh_separation':str(mesh_gap)}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    K=kernel(args.root)
    total=sum(map(sum,K))
    nonzero=[(i-35,j-35) for i,row in enumerate(K) for j,v in enumerate(row) if v]
    negatives=sum(x<0 for row in K for x in row)
    require(total>0 and negatives==349,'kernel sign')
    require(min(i for i,j in nonzero)==-34 and max(i for i,j in nonzero)==34,'row support')
    out={'scope':'Pre-event F277W. Exact surjectivity on a finite detector. No bound on nonnegative source brightness.',
         'program_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
         'hashes':{PATH:HASH},'signed_sum':str(total),'negative_taps':negatives,
         'nonzero_taps':len(nonzero),'rows':[],'geometry':geometry()}
    for i in [-34,34]:
        require([j for k,j in nonzero if k==i]==list(range(-15,16)),'edge columns')
        row=K[i+35][20:51]
        a=coefs(row)
        require(a[0]>0 and evaluate(a,F(1,64))<0 and sum(a)>0,'edge signs')
        record={'kernel_row':i,'columns':[-15,15],'zero':str(row[0]),
                'one_over_64':str(evaluate(row,F(1,64))),'one':str(sum(row)),
                'integer_check':exact_vector(a)}
        out['rows'].append(record)
    steps=[]
    for sign in (1,-1):
        for i in range(0 if sign==1 else -1,51*sign,sign):
            k=i+34*sign
            require(-85<=k<=85 and (k>=34 or k<=-35),'input support')
            require(all(abs(j-k)>34 for j in steps),'row order')
            require(i-k==-34*sign,'tap')
            steps.append(i)
    require(sorted(steps)==list(range(-50,51)),'output coverage')
    out['detector_square']=[-50,50]
    out['input_rows']=[[-84,-35],[34,84]]
    out['input_columns']=[-65,65]
    args.output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
