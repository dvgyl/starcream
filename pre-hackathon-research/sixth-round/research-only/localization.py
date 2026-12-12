"""Check the F277W localization projections with exact integer bounds."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
from math import factorial, floor, ceil, isqrt
from pathlib import Path
import json
import math
import numpy as np
from astropy.io import fits

HERE=Path(__file__).resolve().parent
RECORD='pre-hackathon-research/second-round/records/lensing-extended-aperture.json'
REC_HASH='6233610ab0dd2dcec926f951b5f806c9e32eae29307877ff8078ed79ce550463'
RAW='datasets/cowls/M25/COSJ100018+022138/F277W/'
B=10**9
Q=1<<48
H=1<<56
GUARD=1<<23
APERTURE=20
SKY=F(-15,1000)


def require(test,message):
    if not test:
        raise ValueError(message)


def ceildiv(a,b):
    return -(-a//b)


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def lower(x,digits=12):
    return floor(x*10**digits)


def upper(x,digits=12):
    return ceil(x*10**digits)


def data(root):
    hashes={}
    def load(name,expected):
        buf=(root/name).read_bytes()
        hashes[name]=sha256(buf).hexdigest()
        require(hashes[name]==expected,'input digest')
        return buf
    ext=json.loads(load(RECORD,REC_HASH))
    def array(name,side=209):
        name+='.fits'
        buf=load(RAW+name,ext['raw_sha256']['F277W/'+name])
        z=fits.getdata(BytesIO(buf))
        require(z.shape==(side,side) and z.dtype.itemsize==8 and z.dtype.kind=='f','FITS shape')
        return z
    image=array('data')
    noise=array('noise_map')
    mask=array('mask_extra_galaxies')
    psf=array('psf_71x71',71)
    M=ext['measurements']
    offsets=M['offsets']
    pairs=ext['pairs']
    require(len(pairs)==8 and len(offsets)==6680,'measurement lengths')
    valid=[]
    for i in range(-50,51):
        for j in range(-50,51):
            y,x=i+104,j+104
            if (i*i+j*j<=2500 and mask[y,x]==0 and math.isfinite(image[y,x])
                    and image[y,x]!=-99 and math.isfinite(noise[y,x]) and noise[y,x]>0):
                valid.append([i,j])
    require(valid==sorted(offsets),'pixel selection')
    def value(i,j):
        return F(float(image[i+104,j+104]))
    obs=[value(i,j) for i,j in offsets]
    full=obs+[obs[a]-obs[b] for a,b in pairs]
    require([floor(t*B) for t in full]==M['data_lo'] and [ceil(t*B) for t in full]==M['data_hi'],'observations')
    sys=[]
    for (i,j),v in zip(offsets,obs,strict=True):
        gradient=max(abs(v-value(i+di,j+dj)) for di,dj in ((1,0),(-1,0),(0,1),(0,-1)))
        sys.append(F(2,25)+gradient/10)
    require([floor(t*B) for t in sys]==M['systematic_floor'],'shift limits')
    radii=M['radii']
    require(len(radii)==6688 and all(type(x) is int and x>0 for x in radii),'adopted radii')
    p=[F(float(t)) for t in psf.flat]
    scale=max(v.denominator for v in p)
    integers=[int(v*scale) for v in p]
    require(all(v*scale==t for v,t in zip(p,integers,strict=True)),'dyadic taps')
    require(sum(integers)>0 and sum(t<0 for t in integers)==349,'kernel')
    K=np.array(integers,dtype=object).reshape(71,71)
    return hashes,(offsets,pairs,obs,sys,radii,K,sum(integers))


def scaled_trig():
    angle=F(146573,100000)
    def bounds(n):
        return sum((-1)**k*angle**(2*k+n)/factorial(2*k+n) for k in range(16))
    # The next term is positive. All later terms decrease in magnitude.
    sn=bounds(1)
    cs=bounds(0)
    require(ceil((sn+angle**33/factorial(33))*Q)==floor(sn*Q)+1,'sine precision')
    require(ceil((cs+angle**32/factorial(32))*Q)==floor(cs*Q)+1,'cosine precision')
    return floor(cs*Q),floor(sn*Q)


def sigma2(m):
    # sigma squared equals 300^(m/6)/2500.
    def below(v):
        return (v*2500)**6<=300**m*Q**6
    a,b=0,37*Q
    while b-a>1:
        v=(a+b)//2
        if below(v):
            a=v
        else:
            b=v
    require(below(a) and not below(b),'sigma bounds')
    return a,b


def radius2(i,j,a,b,c,s,pad):
    x=6000*j+1200*b+1460
    y=6000*i+1200*a+760
    err=abs(x)+abs(y)+pad*(c+s+2)
    xx,yy=abs(c*x-s*y),abs(c*y+s*x)
    def scaled(t,u):
        return t*t*46839**2+u*u*10**10
    return (scaled(max(0,xx-err),max(0,yy-err)),scaled(xx+err,yy+err))


def exponential(rlo,rhi,vlo,vhi):
    # The two exponents are r^2/(2 sigma^2). Scale the result by H.
    if rlo>=64*vhi:
        return 0,1+GUARD
    n=24
    lo=max(0,H-ceildiv(H*rhi,vlo<<n))
    hi=ceildiv(H*(vhi<<n),(vhi<<n)+rlo)
    for _ in range(n):
        lo=lo*lo//H
        hi=ceildiv(hi*hi,H)
    return max(0,lo-GUARD),min(H,hi+GUARD)


def foreground():
    c,s=scaled_trig()
    sig=[sigma2(m) for m in range(13)]
    den=2*10**10*Q*46839**2
    scales=[(den*a,den*b) for a,b in sig]
    # For the wide functions, the midpoint rule has a uniform Hessian bound.
    errors=[ceil(F(12,1000)**2*(1+F(100000,46839)**2)*Q*H/(24*a)) for a,b in sig]
    result={}
    for i in range(-APERTURE,APERTURE+1):
        for j in range(-APERTURE,APERTURE+1):
            l,h=[0]*13,[0]*13
            for a in range(-2,3):
                for b in range(-2,3):
                    broad=radius2(i,j,a,b,c,s,0)
                    narrow=radius2(i,j,a,b,c,s,600)
                    for m,(vlo,vhi) in enumerate(scales):
                        lo,hi=exponential(*(narrow if m<5 else broad),vlo,vhi)
                        l[m]+=lo
                        h[m]+=hi
            result[i,j]=[(max(0,x-25*(errors[m] if m>=5 else 0)),
                          min(25*H,y+25*(errors[m] if m>=5 else 0)))
                         for m,(x,y) in enumerate(zip(l,h,strict=True))]
    return result


def check_fg(projected,den,grid):
    total=sum(max(0,int(z)) for z in projected.flat)
    sums=[total*25*H]*13
    for (i,j),bounds in grid.items():
        z=int(projected[85+i,85+j])
        for m,(lo,hi) in enumerate(bounds):
            sums[m]+=z*(hi-25*H if z>=0 else lo)
    require(max(sums)<0,'positive foreground projection')
    return [upper(F(x,25*H*den),15) for x in sums]


def sparse(v,size):
    a=[0]*size
    for i,t in v:
        require(type(i) is int and 0<=i<size and type(t) is int and t and not a[i],'sparse entries')
        a[i]=t
    return a


def one_projection(p,D,inputs,grid):
    offsets,pairs,obs,sys,radii,K,total=inputs
    y0,y1,x0,x1=p['target_rectangle']
    require(-20<=y0<=y1<=20 and -20<=x0<=x1<=20,'target support')
    eff=sparse(p['effective_pixel_weights'],len(offsets))
    contrasts=sparse(p['contrast_weights'],len(pairs))
    direct=eff.copy()
    for (a,b),t in zip(pairs,contrasts,strict=True):
        direct[a]-=t
        direct[b]+=t
    signal=sum(v*w for v,w in zip(obs,eff,strict=True))/D
    systematic=sum(v*abs(w) for v,w in zip(sys,eff,strict=True))/D
    stat=F(sum(r*abs(w) for r,w in zip(radii,direct+contrasts,strict=True)),D*B)
    W=F(sum(eff),D)
    require(W<=0 and W==F(sum(direct),D),'sky signs')
    gap=signal-systematic-stat-SKY*W
    require(gap>0,'no signal after errors')
    L=np.zeros((171,171),dtype=object)
    for (i,j),w in zip(offsets,eff,strict=True):
        if w:
            L[50+i:121+i,50+j:121+j]+=w*K[::-1,::-1]
    den=D*total
    require(sum(L.flat)==sum(eff)*total,'projection integral')
    inside=[]
    far=[]
    others=[]
    for (i,j),t in np.ndenumerate(L):
        i-=85
        j-=85
        if y0<=i<=y1 and x0<=j<=x1:
            inside.append(int(t))
        elif i*i+j*j<=2500:
            others.append(int(t))
        else:
            far.append(int(t))
    require(max(others)<=0 and max(inside)>0 and max(far)>0,'projection signs')
    gg=check_fg(L,den,grid)
    remote_peak_price=F(sum(max(0,w) for w in far),den)
    remote_total_price=F(max(far),den)
    peak_price=F(sum(max(0,w) for w in inside),den)
    total_price=F(max(inside),den)
    prices={'patch_peak':peak_price,'patch_sum':total_price,
            'remote_peak':remote_peak_price,'remote_sum':remote_total_price}
    result={'patch':p['target_rectangle'],'count_nonzero_pixels':sum(v!=0 for v in eff),
            'projection_sha256':sha256((' '.join(hex(v) for v in L.flat)+'\n').encode()).hexdigest(),
            'sky_weight':str(W),'contrast_weights':p['contrast_weights'],
            'foreground_upper_quadrillionths':gg,
            'max_other_inner_projection_quintillionths':upper(F(max(others),den),18),
            'signal_lower_trillionths':lower(signal),'stat_upper_trillionths':upper(stat),
            'systematic_upper_trillionths':upper(systematic),'sky_upper_trillionths':upper(SKY*W),
            'gap_lower_trillionths':lower(gap),'prices_upper_quintillionths':{k:upper(v,18) for k,v in prices.items()},
            'if_dark_minimum_remote_peak':floor(gap/remote_peak_price),
            'if_dark_minimum_remote_sum':floor(gap/remote_total_price),
            'if_dark_minimum_remote_mean':floor(gap/remote_total_price/len(far)),
            'remote_input_count':len(far),'examples':[]}
    for ceiling,kind in [(32,'peak'),(100000,'peak'),(1000000,'sum')]:
        reserve=gap-ceiling*prices['remote_'+kind]
        if reserve<=0:
            continue
        value={'remote_bound_type':kind,'remote_bound':ceiling,
               'patch_sum_lower_trillionths':lower(reserve/total_price),
               'patch_peak_lower_trillionths':lower(reserve/peak_price),
               'lensed_integral_lower_trillionths':lower(reserve/total_price*F('.06')**2)}
        if x1<=-6:
            value['source_integral_lower_trillionths']=lower(reserve/total_price*F('.06')**2*F('.04'))
        result['examples'].append(value)
    return result


class I:
    """A closed interval with integer endpoints in units of 1/Q."""
    __slots__=('l','h')
    def __init__(self,l,h):
        self.l=l
        self.h=h

    def __add__(self,b):
        return I(self.l+b.l,self.h+b.h)

    def __sub__(self,b):
        return I(self.l-b.h,self.h-b.l)

    def __neg__(self):
        return I(-self.h,-self.l)

    def __mul__(self,b):
        terms=(self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h)
        return I(min(terms)//Q,ceildiv(max(terms),Q))

    def __truediv__(self,b):
        require(b.l>0,'positive divisor')
        return self*I(Q*Q//b.h,ceildiv(Q*Q,b.l))

    def square(self):
        a=0 if self.l<=0<=self.h else min(self.l**2,self.h**2)
        return I(a//Q,ceildiv(max(self.l**2,self.h**2),Q))

    def root(self):
        require(self.l>=0,'square root')
        return I(isqrt(self.l*Q),isqrt(self.h*Q)+1)

    def size(self):
        return max(abs(self.l),abs(self.h))


def point(t):
    v=F(t)
    return I(floor(v*Q),ceil(v*Q))


ONE=point(1)
TWO=point(2)
CFS=[point(F(1,2*k+1)) for k in range(32)]


def inverse(z,hyperbolic):
    r=z.square()
    t=z/(ONE+((ONE-r) if hyperbolic else (ONE+r)).root())
    require(t.size()*100<=55*Q,'series argument')
    u=t.square()
    if not hyperbolic:
        u=-u
    v=CFS[-1]
    for a in CFS[-2::-1]:
        v=a+u*v
    result=TWO*t*v
    return I(result.l-1,result.h+1)


def constants():
    e0,e1=point('.128'),point('-.253')
    e=(e0.square()+e1.square()).root()
    q=(ONE-e)/(ONE+e)
    c=((ONE+e1/e)/TWO).root()
    s=((ONE-e1/e)/TWO).root()
    f=(ONE-q.square()).root()
    N=TWO*q/((ONE+q)*f)
    require(q.l>F('.558')*Q and q.h<F('.559')*Q,'q bound')
    require(f.h<F('.830')*Q and N.h<F('.87')*Q,'deflection constants')
    require(sum(F('2.4')**k/factorial(k) for k in range(9))>F('1.830')/F('.170'),'atanh bound')
    require(F('.87')*F('1.2')<F('1.05'),'deflection')
    require((q.square()*s.square()+c.square()).h<F('.592')**2*Q,'rotated scale')
    require(2*F('.55')**65/(65*(1-F('.55')**2))<F(1,Q),'series remainder')
    return q,c,s,f,N


def geometry_checks(width,g,d,det):
    top=F('.403560')+width
    require((F('.177800')+width)**2+F('.02095511620674982')**2<g*g,'shear norm')
    require(F('.06')*F('5.5')+F('.080')-F('.01593327260276')>F('.394'),'integral patch')
    require(F('.06')*F('4.5')+F('.080')-F('.01593327260276')>F('.334'),'all patches')
    require(2*top*F('.592')/(F('1.558')*F('.394'))<d,'tangential strength')
    require(2*top*F('.592')/(F('1.558')*F('.334'))<F('.95'),'global derivative')
    E=F('0.000001')
    require(F('.95')*F('1e-8')/(F('.558')*F('.334'))**2<E,'core perturbation')
    require(1+g+E<F('1.2') and 1-g-d>E,'Lipschitz and strict monotonicity')
    require((1+g)*(1-g-d)-2*E-E**2>det,'determinant')


def ray(y,x,parameters):
    q,c,s,f,N=parameters
    dy=y+point('.029')
    dx=x-point('.080')
    u=c*dx+s*dy
    v=c*dy-s*dx
    psi=(q.square()*u.square()+v.square()+I(0,ceil(F('1e-8')*Q))).root()
    a=N*inverse(f*u/psi,False)
    b=N*inverse(f*v/psi,True)
    g2=point('.02095511620674982')
    g=point('-.177800')
    scale=point('.403560')
    by=y-g2*dx+g*dy-scale*(s*a+c*b)
    bx=x-g2*dy-g*dx-scale*(c*a-s*b)
    return by,bx,(dy.square()+dx.square()).root().h


def geometry(rect,parameters):
    y0,y1,x0,x1=rect
    require(x1<=-5,'left patch')
    s=12
    width_list=[F('.002'),F('.010')]
    target_centre=('-0.02','-0.14') if x1<=-6 else ('-0.03','-0.015')
    cy,cx=map(point,target_centre)
    boxes=[[10*Q,-10*Q,10*Q,-10*Q,0,0] for _ in width_list]
    def axis(start,end,offset):
        return [point(F('.06')*(F(2*k+1,2*s)-F(1,2))+F(offset)) for k in range(start*s,(end+1)*s)]
    ys=axis(y0,y1,'.0320002439118')
    xs=axis(x0,x1,'.01593327260276')
    space=ceil(F('1.2')*F('.06')*F('1.415')*Q/(2*s))
    for y in ys:
        for x in xs:
            by,bx,r=ray(y,x,parameters)
            radius=(by.square()+bx.square()).root().h
            shifted=((by-cy).square()+(bx-cx).square()).root().h
            for k,w in enumerate(width_list):
                pad=space+ceil(w*(F('1.05')*Q+r))
                a=boxes[k]
                a[0]=min(a[0],by.l-pad)
                a[1]=max(a[1],by.h+pad)
                a[2]=min(a[2],bx.l-pad)
                a[3]=max(a[3],bx.h+pad)
                a[4]=max(a[4],radius+pad)
                a[5]=max(a[5],shifted+pad)
    result=[]
    for k,w in enumerate(width_list):
        a,b,c,d,r,t=boxes[k]
        result.append({'half_width_millionths':int(w*10**6),
                       'source_box_yx_millionths':[a*10**6//Q,ceildiv(b*10**6,Q),c*10**6//Q,ceildiv(d*10**6,Q)],
                       'origin_disk_radius_millionths':ceildiv(r*10**6,Q),
                       'alternative_centre_yx':target_centre,
                       'alternative_radius_millionths':ceildiv(t*10**6,Q),
                       'jacobian_lower':(['0.040','0.012'][k] if x1<=-6 else None)})
    return result


def main():
    args=argparse.ArgumentParser()
    args.add_argument('root',type=Path)
    args.add_argument('output',type=Path)
    opts=args.parse_args()
    hashes,inputs=data(opts.root)
    file=HERE/'projections.json'
    p=json.loads(file.read_text())
    require(type(p['denominator']) is int and p['denominator']>0,'weights')
    require(len(p['projections'])>=3,'number of projections')
    model=constants()
    geometry_checks(F('.002'),F('.182'),F('.783'),F('.040'))
    geometry_checks(F('.010'),F('.190'),F('.799'),F('.012'))
    grid=foreground()
    checks=[]
    for v in p['projections']:
        test=one_projection(v,p['denominator'],inputs,grid)
        test['geometry']=geometry(test['patch'],model)
        print(test['patch'],test['if_dark_minimum_remote_peak'],test['geometry'],flush=True)
        checks.append(test)
    record={
        'scope':'Pre-event F277W. This exploratory projection uses the stored statistical radii. The source and foreground have no amplitude cap inside the aperture.',
        'lens_centre_b_gamma1':['0.403560','-0.177800'],
        'core_radius_closed':['0','0.0001'],
        'weights_denominator':p['denominator'],'sky_floor':'-0.015',
        'projection_file_sha256':digest(file),'program_sha256':digest(Path(__file__)),
        'hashes':hashes,'checks':checks,
        'examples_scope':'The source integral uses the continuous model and half-width 0.002. For half-width 0.010 multiply its stated lower bound by 0.3.'
    }
    opts.output.write_text(json.dumps(record,sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    main()
