"""Check a growth lower bound for a dark patch in the measured F277W field."""
import argparse
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json
import runpy
import numpy as np

HERE=Path(__file__).resolve().parent
L=runpy.run_path(str(HERE/'localization.py'))
require=L['require']
B=L['B']


def main():
    args=argparse.ArgumentParser()
    args.add_argument('root',type=Path)
    args.add_argument('output',type=Path)
    args.add_argument('--theorem',type=Path,default=HERE.parent/'theorem')
    opts=args.parse_args()
    O=runpy.run_path(str(opts.theorem/'order.py'))
    hashes,inputs=L['data'](opts.root)
    offsets,pairs,obs,sys,radii,K,total=inputs
    kernel,measured=O['input_data'](opts.root)
    d,b,counts=O['peel'](measured,kernel)
    O['leading'](d,b,kernel,False)
    require(int(b[O['DISK']].min())>0,'outer location of undetected inputs')
    source=HERE/'measurement-weights.json'
    p=json.loads(source.read_text())
    D=p['denominator']
    require(type(D) is int and D>0 and p['target_rectangle']==[-2,2,-7,-5],'projection form')
    w=L['sparse'](p['effective_pixel_weights'],6680)
    t=L['sparse'](p['contrast_weights'],8)
    direct=w.copy()
    for (i,j),v in zip(pairs,t,strict=True):
        direct[i]-=v
        direct[j]+=v
    signal=sum(z*v for z,v in zip(obs,w,strict=True))/D
    stat=F(sum(r*abs(v) for r,v in zip(radii,direct+t,strict=True)),D*B)
    syst=sum(e*abs(v) for e,v in zip(sys,w,strict=True))/D
    W=F(sum(w),D)
    neg=F(-sum(min(v,0) for v in w),D)
    gap=signal-stat-syst-L['SKY']*W
    require(W<=0 and gap>F('.002'),'measured gap')
    depths=[int(d[i+128,j+128]) for (i,j),v in zip(offsets,w,strict=True) if v<0]
    require(min(depths)==50,'detector depth')
    plus=np.maximum(K,0)
    psum=sum(plus.flat)
    q=np.zeros((171,171),dtype=object)
    for (i,j),v in zip(offsets,w,strict=True):
        if v:
            q[50+i:121+i,50+j:121+j]+=v*plus[::-1,::-1]
    y,x=np.mgrid[-85:86,-85:86]
    patch=(abs(y)<=2)&(abs(x+6)<=1)
    require(max(q[~patch])<=0 and sum(q.flat)==sum(w)*psum,'clipped signs')
    fg=L['check_fg'](q,D*psum,L['foreground']())
    eta=F(psum-total,total)
    mu=F(min(v for v in K.flat if v>0),psum)
    amplitude_bound=max(v+s+F(r,B)-L['SKY'] for v,s,r in zip(obs,sys,radii[:6680],strict=True))
    require(amplitude_bound<6,'measured upper bound')
    require(eta>0 and gap/(eta*neg)>10,'initial light')
    require(mu/(2*eta)>F('3e-11'),'step factor')
    cutoff=F('1e-15')
    require(10*mu/cutoff>12,'absorb the bounded response')
    # Every central Gaussian mean is at least 0.001 for either foreground rule.
    exp_bound=(F('.02060')**2+F('.01360')**2)/(F('.46839')**2*2*F('.02')**2)
    a=F('3.5')
    exp_hi=sum(a**k/factorial(k) for k in range(11))+a**11/factorial(11)/(1-a/12)
    require(exp_bound<a and (1/exp_hi-F(1,2**33))/25>F('.001'),'central Gaussian')
    require(F(plus[35,35],psum)>F('.1') and [0,0] in offsets,'central tap')
    require(10000*(6*cutoff/10+cutoff*eta)<F(1,2),'foreground fraction')
    files=[Path(__file__),source,HERE/'localization.py',*(opts.theorem/x for x in ('order.py','oblique.py','signed_rows.py'))]
    report={
        'scope':'Pre-event. Actual measured pixels. Nominal allowances. Nonnegative source and foreground. Sky at least -0.015. The 5 by 3 input patch is dark.',
        'hashes':hashes,'replay_hashes':{file.name:L['digest'](file) for file in files},
        'patch':p['target_rectangle'],'highest_measured_depth':len(counts),
        'minimum_negative_weight_depth':min(depths),'nonzero_effective_weights':sum(v!=0 for v in w),
        'sky_weight':str(W),'sum_negative_magnitudes':str(neg),'denominator':D,'contrasts':p['contrast_weights'],
        'signal_lower_trillionths':L['lower'](signal),'stat_upper_trillionths':L['upper'](stat),
        'systematic_upper_trillionths':L['upper'](syst),'sky_upper_trillionths':L['upper'](L['SKY']*W),
        'gap_lower_trillionths':L['lower'](gap),'clipped_foreground_upper_quadrillionths':fg,
        'negative_mass':str(eta),'minimum_clipped_positive_tap':str(mu),
        'maximum_measured_response_upper_trillionths':L['upper'](amplitude_bound),
        'signed_fraction_upper':str(cutoff),'outer_peak_lower_coefficient':str(5*F('3e-11')**49),
        'outer_peak_lower_exponent':50}
    opts.output.write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    main()
