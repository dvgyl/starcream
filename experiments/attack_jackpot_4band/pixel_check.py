"""Check a dense finite-field fit against the individual discovery pixels."""
import json
import math
import hashlib
import zlib
import numpy as np
from astropy.io import fits
from scipy.fft import rfftn,irfftn,next_fast_len
from design import OUT,M25,Q,grid

def band_fit(z,w):
    base=M25/z["lens"]/z["band"]
    data,noise,mask,kr=[np.asarray(fits.getdata(base/(s+".fits")),float) for s in ("data","noise_map","mask_extra_galaxies","psf_71x71")]
    n=z["shape"];mid=n//2;y,x=np.indices(data.shape)
    exposure=(noise>0)&np.isfinite(data)&np.isfinite(noise)&(data!=-99)
    sig=np.maximum(noise,z["noise_floor_micro"]/Q)
    ker=kr.reshape(z["psf_side"],-1).copy();ker/=ker.sum();h=len(ker)//2
    side=next_fast_len(n+2*h);pad=np.zeros((side,side));pad[:len(ker),:len(ker)]=ker
    fft=rfftn(np.roll(pad,(-h,-h),axis=(0,1)))
    def blur(im,adjoint=False):
        return irfftn(rfftn(im,s=(side,side),axes=(0,1))*(fft.conj() if adjoint else fft),s=(side,side),axes=(0,1))[:n,:n]
    center,half,shift,cell,s=grid(z["lens"],z["band"])
    t=[]
    for cy,cx in center:
        ap=np.ones_like(data)
        for arr,c in [(y,cy),(x,cx)]:
            step=int(s/cell)
            lo=(2*(arr-mid)-1)*step;hi=lo+2*step
            ap*=np.maximum(0,np.minimum(hi,2*(c+half))-np.maximum(lo,2*(c-half)))/(2*step)
        t.append(ap)
    p,q=([1,4] if z["lens"]=="COSJ095920+015851" else w["ratio"]);v=q*t[0]-p*t[1];active=(v!=0);coef=v[active]
    rad=w["host_radius_pix"];g=np.maximum(0,rad**2-(y-mid)**2-(x-mid)**2)**2
    host=((w["host_peak_micro"]*g+rad**4//2)//rad**4)/Q
    fixed=blur(host);sky=z["sky_micro"]/Q;rho=z["rho_micro"]/Q
    def project(a,locked):
        a[~exposure]=0
        if not locked:return np.maximum(0,a)
        z0=a[active].copy(); bound=float(abs(z0).max()/min(abs(coef))+1)
        left,right=-bound,bound
        for _ in range(36):
            t0=(left+right)/2
            if coef@np.maximum(0,z0-t0*coef)>0:left=t0
            else:right=t0
        a[active]=z0-(left+right)*.5*coef
        return np.maximum(0,a)
    relative=np.where(exposure,(sig[exposure].min()/sig)**2,0.)
    im0=project(data-fixed-sky-1.3*sig,False)
    boxes=z["rectangles"]; info=[]
    for locked in (False,True):
        x0=project(im0.copy(),locked);cur=x0.copy();moment=1.;b=sky
        for iteration in range(115):
            pred=blur(cur)+fixed+b
            # Fit individual pixels. The sums also enter at their measured error scales.
            diff=pred-data
            pixel_res=np.sign(diff)*np.maximum(0,abs(diff)-1.8*sig)
            grad=relative*pixel_res
            corr=np.zeros_like(grad);counts=np.zeros_like(grad)
            for (y0,y1,x1,x2),(_,_,r) in zip(boxes,z["rows"]):
                sl=np.s_[y0:y1,x1:x2];value=float(diff[sl].sum());limit=.75*r/Q
                if abs(value)>limit:
                    corr[sl]+=(value-math.copysign(limit,value))/diff[sl].size
                    counts[sl]+=1
            grad+=corr/np.maximum(1,counts)
            nxt=project(cur-.5*blur(grad,True),locked)
            new=(1+math.sqrt(1+4*moment**2))/2
            cur=nxt+(moment-1)/new*(nxt-x0)
            x0=nxt;moment=new
            if iteration%8==0:
                change=float(np.mean(diff[exposure]));b=np.clip(b-change*.7,sky-rho,sky+rho)
        pred=blur(x0)+fixed+b;resid=pred-data
        full=exposure&(mask==0);inner=full&(np.hypot(y-mid,x-mid)*float(s)<=1.8)
        err=np.abs(resid)/sig
        bank=max(abs(float(resid[y0:y1,x1:x2].sum()))/(r/Q) for (y0,y1,x1,x2),(_,_,r) in zip(boxes,z["rows"]))
        sums=[float((ap*x0).sum()) for ap in t]
        info.append(dict(equal_ratio_enforced=locked,aperture_native=sums,ratio=sums[0]/sums[1],sky=b,
                         max_full_sigma=float(err[full].max()),max_inner_sigma=float(err[inner].max()),
                         full_above_six=int((err[full]>6).sum()),inner_above_six=int((err[inner]>6).sum()),
                         worst_bank_fraction=bank))
    # Fix the small integer rounding difference in the two aperture totals.
    if info[1]["full_above_six"] or info[1]["worst_bank_fraction"]>=.999:
        return dict(lens=z["lens"],band=z["band"],trials=info),None,None
    fitted_sky_micro=round(b*Q)
    denom=(2*int(s/cell))**2
    signed=np.rint(v*denom).astype(np.int64)
    counts=np.rint(x0*Q).astype(np.int64)
    defect=int((counts*signed).sum());values=np.unique(signed[signed!=0])
    # Build a Bezout relation on a few bright pixels of each aperture weight.
    gcd=0;adjustments=[]
    for val in values:
        old=gcd;gcd=math.gcd(gcd,int(val))
        if old==0:a,b=0,gcd//int(val)
        else:
            mod=abs(int(val))//gcd
            a=pow(old//gcd,-1,mod) if mod>1 else 0
            b=(gcd-a*old)//int(val)
        adjustments=[a*t for t in adjustments]+[b]
    if defect%gcd:raise ArithmeticError("Aperture ratio cannot be rounded exactly")
    for val,mult in zip(values,adjustments):
        indices=np.flatnonzero(signed==val);k=indices[np.argmax(counts.ravel()[indices])]
        counts.flat[k]-=mult*(defect//gcd)
    for kk in np.flatnonzero(counts<0):
        val=int(signed.flat[kk]);other=np.flatnonzero(signed*val<0)
        ii=other[np.argmax(counts.ravel()[other])];opp=int(signed.flat[ii]);g=math.gcd(abs(val),abs(opp))
        extra=math.ceil(-int(counts.flat[kk])/(abs(opp)//g))
        counts.flat[kk]+=extra*(abs(opp)//g);counts.flat[ii]+=extra*(abs(val)//g)
    if counts.max()>=2**32 or counts.min()<0 or int((counts*signed).sum())!=0:raise ArithmeticError("Dense witness rounding failed")
    data_bytes=zlib.compress(counts.astype("<u4").tobytes(),9)
    choice=dict(lens=z["lens"],band=z["band"],ratio=[p,q],sky_micro=fitted_sky_micro,
                sha256=hashlib.sha256(data_bytes).hexdigest())
    return dict(lens=z["lens"],band=z["band"],trials=info),choice,data_bytes
def main():
    rows=json.loads((OUT/"jwst.json").read_text());w={(a["lens"],a["band"]):a for a in json.loads((OUT/"equal_colour.json").read_text()) if a["psf"]=="signed"}
    results=[];found={}
    for row in rows:
        res,choice,blob=band_fit(row,w[row["lens"],row["band"]]);results.append(res)
        if res["trials"][1]["full_above_six"]==0 and res["trials"][1]["worst_bank_fraction"]<.999:found[row["lens"],row["band"]]=(choice,blob)
        print(row["lens"],row["band"],[(a["full_above_six"],a["inner_above_six"],round(a["worst_bank_fraction"],2)) for a in res["trials"]],flush=True)
    dense=OUT/"dense_scenes";dense.mkdir(exist_ok=True);accepted=[]
    for (lens,band),(choice,blob) in found.items():
        if not all((lens,b) in found for b in ("F150W","F277W")):continue
        (dense/(lens+"_"+band+".u32le.zlib")).write_bytes(blob);accepted.append(choice)
    (OUT/"dense.json").write_text(json.dumps(accepted,indent=2)+"\n")
    (OUT/"pixel_check.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
