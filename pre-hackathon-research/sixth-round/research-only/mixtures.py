"""Verify localization and one common scene after changing the signed PSF."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import runpy
import numpy as np

HERE=Path(__file__).resolve().parent
L=runpy.run_path(str(HERE/'localization.py'))
require=L['require']
digest=L['digest']
lower=L['lower']
upper=L['upper']
RECORDS={'area-near.json':'6c47fa543d5b7adc539f7c66589ac5f963a15e0288d9d639892a40b3ac33629b',
         'midpoint-near.json':'bd30edd3a5df1d66d61cac40367757aa7afe9d633842a4778fe90e1fbc7e0cf5'}


def transfer(root,records,inputs,negative):
    offsets,pairs,obs,sys,radii,K,total=inputs
    files=[]
    for name,expected in RECORDS.items():
        path=records/name
        require(digest(path)==expected,'near fit hash')
        a=json.loads(path.read_text())
        require(a['inputs_sha256']['lensing-extended-aperture.json']==L['REC_HASH'],'near fit reference')
        require(a['centre_micro']==[403560,-177800] and a['max_half_width_micro']==[2000,2000],'near box')
        require(a['core_radius_arcsec']==['0','0.0001'],'core')
        files.append(a)
    area,mid=files
    require(mid['inputs_sha256']['area-near.json']==RECORDS['area-near.json'],'area fit reference')
    ext=json.loads((root/L['RECORD']).read_text())
    scene,=[v for v in ext['fits'] if v['name']=='near']
    require(scene['N']==24 and scene['x_denominator']==10**10,'near scene units')
    x=L['sparse'](scene['x_nonzero'],590)
    D=scene['x_denominator']
    require(min(x[:-1])>=0 and sum(x[:-1])<=32*D and F(x[-1],D)==L['SKY'],'scene signs')
    h=scene['h']
    require(len(h)==len(offsets) and all(type(t) is int for t in h),'shifts')
    shift=max(F(abs(t),v) for t,v in zip(h,ext['measurements']['systematic_floor'],strict=True))
    require(shift<=1,'systematic shifts')
    for fields in (area['scene'],mid):
        require(fields['N']==24 and sum(x[:-1])==fields['amplitude_sum'] and x[-1]==fields['sky'],'scene')
        z=fields['systematic']
        require(shift==F(z['numerator'],z['denominator']),'systematic limit')
    peak=F(max(x[:576]),D)
    foreground=F(sum(x[576:-1]),D)
    height=peak+foreground
    outer_count=171**2-sum(i*i+j*j<=2500 for i in range(-50,51) for j in range(-50,51))
    require(height<32 and outer_count*peak<1000000,'outer limits')
    require([g['side'] for g in mid['levels']]==[2,4,8,16,32,64,128],'sampling list')
    loss=negative*height
    tests=[]
    for record in [area]+mid['levels']:
        t,=[v for v in record['tests'] if v['half_width_micro']==[2000,2000]]
        require(len(t['foreground'])==2,'both foreground rules')
        spare=[]
        for case in t['foreground']:
            fit=case.get('fit',case)
            require(fit['checked']==6688 and fit['failed_rows']==[],'near fit')
            native=F(fit['minimum_slack'],fit['slack_denominator'])
            require(native>2*loss,'insufficient slack')
            spare.append({'signed_minimum_slack_trillionths':lower(native),
                          'remaining_slack_trillionths':lower(native-2*loss)})
        tests.append({'sampling_side':record.get('side','continuous'),'foreground':spare})
    return {'fit_input_hashes':RECORDS,'scene_denominator':D,'amplitude_numerator':sum(x[:-1]),
            'sky_numerator':x[-1],'systematic_ratio':str(shift),
            'maximum_source_coefficient':str(peak),'total_foreground_amplitudes':str(foreground),
            'preconvolution_upper':str(height),'outer_source_sum_upper':str(outer_count*peak),
            'pixel_change_upper_trillionths':upper(loss),'difference_change_upper_trillionths':upper(2*loss),
            'all_cases':tests}


def check(p,D,inputs,grid,original):
    offsets,_,_,_,_,K,total=inputs
    w=L['sparse'](p['effective_pixel_weights'],len(offsets))
    pos=[tuple(o) for o,v in zip(offsets,w,strict=True) if v>0]
    require(len(pos)==1 and sum(x*x for x in pos[0])<=49,'positive support')
    plus=np.maximum(K,0)
    positive_sum=sum(plus.flat)
    # Accumulate each tap with its original offset, independently of array reversal.
    indices=np.argwhere(plus>0)
    ys=70-indices[:,0]
    xs=70-indices[:,1]
    taps=plus[indices[:,0],indices[:,1]]
    back=np.zeros((171,171),dtype=object)
    for (i,j),v in zip(offsets,w,strict=True):
        if v:
            back[50+i+ys,50+j+xs]+=v*taps
    den=D*positive_sum
    require(sum(back.flat)==sum(w)*positive_sum,'signed weight total')
    y0,y1,x0,x1=p['target_rectangle']
    require([y0,y1,x0,x1]==original['patch'],'patch order')
    yy,xx=np.mgrid[-85:86,-85:86]
    patch=(yy>=y0)&(yy<=y1)&(xx>=x0)&(xx<=x1)
    outer=(yy**2+xx**2)>2500
    require(max(back[~patch])<=0 and max(back[outer])==0,'positive exterior contribution')
    G=L['check_fg'](back,den,grid)
    prices={'patch_peak':F(sum(max(v,0) for v in back[patch]),den),
            'patch_sum':F(max(back[patch]),den)}
    require(all(upper(v,18)<=original['prices_upper_quintillionths'][k] for k,v in prices.items()),'mixture prices')
    gap=F(original['gap_lower_trillionths'],10**12)
    peak=gap/prices['patch_peak']
    amount=gap/prices['patch_sum']
    result={'patch':p['target_rectangle'],'only_positive_offset':list(pos[0]),
            'clipped_foreground_upper_quadrillionths':G,'clipped_max_outside':0,
            'clipped_prices_upper_quintillionths':{k:upper(v,18) for k,v in prices.items()},
            'uncapped_patch_peak_lower_trillionths':lower(peak),
            'uncapped_patch_sum_lower_trillionths':lower(amount),
            'uncapped_lensed_integral_lower_trillionths':lower(amount*F('.06')**2)}
    if x1<=-6:
        result['uncapped_source_integral_lower_trillionths']=lower(amount*F('.06')**2*F('.04'))
    return result


def main():
    args=argparse.ArgumentParser()
    args.add_argument('root',type=Path)
    args.add_argument('output',type=Path)
    args.add_argument('--records',type=Path)
    opts=args.parse_args()
    records=opts.records or opts.root/'pre-hackathon-research/fifth-round/records'
    source=HERE/'projections.json'
    weights=json.loads(source.read_text())
    hashes,inputs=L['data'](opts.root)
    K,total=inputs[-2:]
    positive_sum=sum(max(0,v) for v in K.flat)
    N=F(positive_sum-total,total)
    l1=sum(abs(F(v,total)-F(max(v,0),positive_sum)) for v in K.flat)
    require(N>0 and l1==2*N,'total variation')
    radius2=max((i-35)**2+(j-35)**2 for (i,j),v in np.ndenumerate(K) if v>0)
    require(radius2<43**2,'support')
    common=transfer(opts.root,records,inputs,N)
    grid=L['foreground']()
    checks=[]
    for item in weights['projections']:
        original=L['one_projection'](item,weights['denominator'],inputs,grid)
        checks.append(check(item,weights['denominator'],inputs,grid,original))
    result={'scope':'Pre-event control. Set negative PSF entries to zero, then renormalize. The clipped endpoint needs no source brightness bound. For mixtures, multiply both outer prices by the signed fraction.',
            'program_hashes':{p.name:digest(p) for p in [Path(__file__),HERE/'localization.py',source]},
            'hashes':hashes,'negative_mass':str(N),'normalized_l1_change':str(l1),
            'positive_kernel_support_radius_squared':radius2,'transfer':common,'checks':checks}
    opts.output.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    main()
