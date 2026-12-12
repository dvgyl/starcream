"""Verify a sharp two-corruption threshold in the F277W test."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, floor
from pathlib import Path
import json
import runpy
import numpy as np

HERE=Path(__file__).resolve().parent
fields=runpy.run_path(str(HERE/'fields.py'))
T=fields['T']
J=1<<33
S=1<<24


def require(test,msg):
    if not test:
        raise ValueError(msg)


def lo(x):
    return floor(x*10**12)


def hi(x):
    return ceil(x*10**12)


def budget(i,j):
    return F('.400') if i*i+j*j<=16 else F('.185')


def scatter(w,offsets,K):
    out=np.zeros((171,171),dtype=object)
    for (i,j),v in zip(offsets,w,strict=True):
        if v:
            out[50+i:121+i,50+j:121+j]+=v*K[::-1,::-1]
    return out


def check_column(weights,p,D,offsets,K,means):
    Z=scatter(weights,offsets,K)
    total=sum(K.flat)
    den=D*total
    require(sum(Z.flat)==sum(weights)*total,'weight integral')
    y,x=np.mgrid[-85:86,-85:86]
    a,b,c,d=p['patch']
    patch=(a<=y)&(y<=b)&(c<=x)&(x<=d)
    outer=y*y+x*x>2500
    require(max(Z[~patch & ~outer])<=0,'positive inner leakage')
    if min(K.flat)>=0:
        require(max(Z[~patch])<=0,'positive clipped leakage')
    pos=np.maximum(Z,0).ravel()
    neg=np.minimum(Z,0).ravel()
    G=means.reshape(171*171,26,2).astype(object)
    projections=pos@G[:,:,1]+neg@G[:,:,0]
    require(max(projections)<0,'positive foreground projection')
    return {'patch_peak':F(sum(max(0,t) for t in Z[patch]),den),
            'patch_sum':F(max(Z[patch]),den),'outer_peak':F(sum(max(0,t) for t in Z[outer]),den),
            'outer_sum':F(max(0,max(Z[outer])),den)}, {
            'maximum_foreground_projection_trillionths':hi(F(max(projections),den*T)),
            'peak_foreground_component':int(np.argmax(projections))//2,
            'foreground_rule':int(np.argmax(projections))%2,
            'kernel_projection_sha256':sha256((' '.join(hex(x) for x in Z.flat)+'\n').encode()).hexdigest()}


def detector_proof(L,inputs,means,record):
    offsets,pairs,obs,sys,radii,K,total=inputs
    D=record['weight_denominator']
    require(type(D) is int and D>0,'dual scale')
    union=set()
    results=[]
    for p in record['projections']:
        w=L['sparse'](p['effective_pixel_weights'],len(offsets))
        active={k for k,v in enumerate(w) if v}
        require(not active&union,'overlapping detectors')
        union.update(active)
        positive=[offsets[k] for k in active if w[k]>0]
        require(len(positive)==1 and sum(w)<=0,'weight signs')
        data=sum(v*t for v,t in zip(w,obs,strict=True))/D
        cost=sum(abs(v)*budget(*o) for v,o in zip(w,offsets,strict=True))/D
        sky=F(sum(w),D)*L['SKY']
        gap=data-cost-sky
        prices,signed=check_column(w,p,D,offsets,K,means)
        clipped_prices,clipped=check_column(w,p,D,offsets,np.maximum(K,0),means)
        joint={k:max(v,clipped_prices[k]) for k,v in prices.items()}
        spare=gap-100000*joint['outer_peak']
        require(spare>0 and gap>0,'insufficient brightness reserve')
        rows={'patch':p['patch'],'support_size':len(active),'positive_offset':positive[0],
              'weighted_data_lower_trillionths':lo(data),'error_upper_trillionths':hi(cost),
              'sky_upper_trillionths':hi(sky),'gap_lower_trillionths':lo(gap),
              'signed':signed,'clipped':clipped,
              'prices_upper_quintillionths':{k:ceil(v*10**18) for k,v in joint.items()},
              'slack_lower_trillionths':lo(spare),
              'clipped_uncapped_peak_lower_trillionths':lo(gap/clipped_prices['patch_peak']),
              'clipped_uncapped_sum_lower_trillionths':lo(gap/clipped_prices['patch_sum']),
              'signed_dark_outer_peak_minimum':floor(gap/joint['outer_peak']),
              'all_mixtures_peak_lower_trillionths':lo(spare/joint['patch_peak']),
              'all_mixtures_sum_lower_trillionths':lo(spare/joint['patch_sum'])}
        print('test',rows['support_size'],positive[0],lo(spare),flush=True)
        results.append(rows)
    require(len(results)==3 and sorted(v['positive_offset'] for v in results)==sorted(record['dropped']),'positive sites')
    return {'tests':results,'distinct_pixels':len(union),'pairwise_disjoint':True}


def predict(image,K):
    den=sum(K.flat)
    kl=np.array([int(t)*J//den for t in K.flat],dtype=np.int64).reshape(71,71)
    kh=np.array([-((-int(t)*J)//den) for t in K.flat],dtype=np.int64).reshape(71,71)
    require(sum(max(abs(int(a)),abs(int(b))) for a,b in zip(kl.flat,kh.flat,strict=True))*int(image.max())<2**63,'detector integer range')
    def conv(x,j):
        windows=np.lib.stride_tricks.sliding_window_view(x,(71,71))
        return np.einsum('ijkl,kl->ij',windows,j[::-1,::-1],dtype=np.int64,optimize=False)
    bottom=conv(image[:,:,0],np.maximum(0,kl))+conv(image[:,:,1],np.minimum(0,kl))
    top=conv(image[:,:,1],np.maximum(0,kh))+conv(image[:,:,0],np.minimum(0,kh))
    require(np.all(bottom<=top),'prediction order')
    return bottom,top


def dark_fit(inputs,means,record):
    offsets,pairs,obs,sys,radii,K,total=inputs
    x=record['zero_source_amplitudes_then_sky']
    D=record['scene_denominator']
    require(type(D) is int and D>0 and len(x)==14 and all(type(v) is int for v in x),'scene scale')
    sky=F(x[13],D)
    require(min(x[:13])>=0 and sum(x[:13])<=32*D and sky>=F('-.015'),'scene signs')
    scale=D*(T//S)
    require(sum(x[:13])*T+scale<2**63,'scene integer range')
    values=np.einsum('ijmkl,m->ijkl',means,np.array(x[:13],dtype=np.int64),dtype=np.int64,optimize=False)
    values[:,:,:,0]//=scale
    values[:,:,:,1]=(values[:,:,:,1]+scale-1)//scale
    omitted={tuple(o) for o in record['dropped']}
    require(len(omitted)==3 and omitted.issubset(set(map(tuple,offsets))),'omitted rows')
    results=[]
    for k,kernel in enumerate((K,np.maximum(K,0))):
        for mode in range(2):
            bottom,top=predict(values[:,:,mode,:],kernel)
            metrics=[]
            bad=[]
            for idx,(i,j) in enumerate(offsets):
                delta=sky-obs[idx]
                aa=F(int(bottom[i+50,j+50]),S*J)+delta
                bb=F(int(top[i+50,j+50]),S*J)+delta
                limit=budget(i,j)
                if (i,j) in omitted:
                    bad.append(max(aa,-bb)/limit)
                else:
                    cost=max(abs(aa),abs(bb))
                    metrics.append((cost/limit,limit-cost,idx))
            ratio,_,idx=max(metrics)
            require(len(metrics)==6677 and ratio<1 and min(bad)>1,'dark scene')
            results.append({'kernel':['signed','clipped'][k],'foreground':['25 points','continuous'][mode],
                            'checked':len(metrics),'worst_offset':offsets[idx],
                            'maximum_ratio_upper_trillionths':hi(ratio),
                            'minimum_slack_lower_trillionths':lo(min(v[1] for v in metrics)),
                            'deleted_min_ratio_lower_trillionths':lo(min(bad))})
            print('fit',k,mode,hi(ratio),flush=True)
    return {'dropped':record['dropped'],'foreground_sum':str(F(sum(x[:13]),D)),'sky':str(sky),'cases':results}


def geometry(L,record):
    p=record['projections']
    a,b,c,d=p[0]['patch']
    require(d<=0 and all(a<=y<=h<=b and c<=x<=j<=d for y,h,x,j in [t['patch'] for t in p]),'union bounds')
    model=L['constants']()
    require(F('.1798')**2+F('.02095511620674982')**2<F('.182')**2,'shear')
    result=0
    s=6
    for j in range(c,d+1):
        xlower=F('.08')-F('.01593327260276')-F('.06')*(j+F(1,2))
        require(xlower>F('.034'),'distance from lens')
        strength=2*F('.40556')*F('.592')/(F('1.558')*xlower)
        require(strength*F('1e-8')/(F('.558')*xlower)**2<F('.001'),'core perturbation')
        lip=max(F('1.19'),strength-F('.81'))
        spatial=ceil(lip*F('.06')*F('1.415')*L['Q']/(2*s))
        for col in range(j*s,(j+1)*s):
            x=L['point'](F('.06')*(F(2*col+1,2*s)-F(1,2))+F('.01593327260276'))
            for row in range(a*s,(b+1)*s):
                y=L['point'](F('.06')*(F(2*row+1,2*s)-F(1,2))+F('.0320002439118'))
                by,bx,r=L['ray'](y,x,model)
                pad=spatial+ceil(F('.002')*(F('1.05')*L['Q']+r))
                result=max(result,(by.square()+bx.square()).root().h+pad)
    return {'input_union':p[0]['patch'],'origin_radius_millionths':L['ceildiv'](result*10**6,L['Q']),
            'lens_centre_millionths':[403560,-177800],'half_widths_millionths':[2000,2000],
            'core_radius_arcsec':['0','0.0001']}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--localization',type=Path)
    parser.add_argument('--witnesses',type=Path)
    args=parser.parse_args()
    lab=args.root/'pre-hackathon-research'
    if args.localization is None:
        args.localization=lab/'sixth-round'/'research-only'/'localization.py'
    L=runpy.run_path(str(args.localization))
    file=args.witnesses or lab/'ninth-round'/'records'/'witnesses.json'
    record=json.loads(file.read_text())
    hashes,inputs=L['data'](args.root)
    means,orders=fields['fields'](L)
    paths=[Path(__file__),file,HERE/'fields.py',HERE/'field.cc',args.localization]
    proof={'scope':'Pre-event two-zone test. Arbitrary unreliability at two detector pixels. Exact all-dark fit after dropping three. No differences.',
           'hashes':hashes,'program_hashes':{p.name:L['digest'](p) for p in paths},
           'mean_field_sha256':sha256(means.astype('>i8').tobytes()).hexdigest(),
           'simpson_subintervals':orders,'limits':['0.400 through radius 4','0.185 beyond radius 4'],
           'sky_floor':'-0.015','outer_peak_limit':100000,
           'lower':detector_proof(L,inputs,means,record),
           'upper':dark_fit(inputs,means,record),'geometry':geometry(L,record)}
    args.output.write_text(json.dumps(proof,sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    main()
