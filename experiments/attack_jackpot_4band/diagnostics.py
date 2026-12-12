"""Test the released scenes against individual pixels and inspect the sky controls."""
import hashlib
import io
import json
import math

import numpy as np
from astropy.io import fits
from PIL import Image
from scipy.signal import fftconvolve
from scipy.spatial import cKDTree
import requests

from design import OUT,M25,JW,Q

def published_flux(hst):
    # The original colour bar has a 0.1 spacing between ticks, every 340.2 raster rows.
    reg=json.loads((OUT/"registration.json").read_text())
    raw=requests.get(reg["source"],timeout=30).content
    if hashlib.sha256(raw).hexdigest()!=reg["sha256"]:raise ValueError("The published figure changed")
    fig=np.asarray(Image.open(io.BytesIO(raw)).convert("RGB"))
    ybar=np.arange(1074,3111)
    colors=fig[ybar,3230];unique,inv=np.unique(colors,axis=0,return_inverse=True)
    levels=(3113.-ybar)/3402.
    lower=np.array([levels[inv==i].min() for i in range(len(unique))])
    upper=np.array([levels[inv==i].max() for i in range(len(unique))])
    # Extend the lowest printed interval down to zero.
    lower[np.argmin(lower)]=0.
    Y,X=np.mgrid[2450:2940,1210:1630]
    rgb=fig[Y,X];_,color_id=cKDTree(unique.astype(float)).query(rgb)
    fx=(X+.5)*820/3370-.5-271;fy=(Y+.5)*766/3150-.5-509
    best=reg["fits"]["F814W"][0];phi,cx,cy,scale=best["fit"];sign=best["parity"]
    dx,dy=(fx-124)/50.6,(fy-124)/50.6
    x=cx+scale*(np.cos(phi)*dx-sign*np.sin(phi)*dy);y=cy+scale*(np.sin(phi)*dx+sign*np.cos(phi)*dy)
    # Use precisely the detector pixels in the HST certificate aperture.
    ap=(np.rint(x)-53)**2+(np.rint(y)-108)**2<=8.5**2
    if ap[0].any() or ap[-1].any() or ap[:,0].any() or ap[:,-1].any():raise ValueError("The raster crop clips the target")
    pix_area=1/((50.6*3370/820)*.05*(50.6*3150/766)*.05)
    cal=hst["F814W"]["header"]["uJy_per_rate"]
    cap=[float(arr[color_id][ap].sum()*pix_area*cal) for arr in (lower,upper)]
    return dict(aperture_uJy_printed_range=cap,figure_peak_rate=float(upper[color_id][ap].max()),
                original_model_pixel_arcsec=.05,figure_url=reg["source"])

def measure(z,w):
    folder=M25/z["lens"]/z["band"];n=z["shape"];mid=n//2;y,x=np.indices((n,n))
    raw,noise,mask,k=[np.array(fits.getdata(folder/(f+".fits")),float) for f in ("data","noise_map","mask_extra_galaxies","psf_71x71")]
    p=k.reshape(z["psf_side"],-1).copy();p/=p.sum();s=.03 if z["band"]=="F150W" else .06
    valid=np.isfinite(raw)&np.isfinite(noise)&(noise>0)&(raw!=-99)
    precision=np.maximum(noise,z["noise_floor_micro"]/Q)
    peak=w["host_peak_micro"];R=w["host_radius_pix"];core=np.maximum(0,R**2-(y-mid)**2-(x-mid)**2)
    emission=((peak*core**2+R**4//2)//R**4).astype(float)/Q
    for yy,xx,m in w["points"]:emission[yy,xx]+=m/Q
    pred=fftconvolve(emission,p,mode="same")+(w["sky_shift_micro"]+z["sky_micro"])/Q
    standardized=np.abs(pred-raw)/np.maximum(precision,1e-15)
    inner=valid&(mask==0)&(np.hypot(y-mid,x-mid)*s<=1.8)
    rad=np.hypot(y-mid,x-mid)*s
    blank=valid&(mask==0)&(rad>=4.)&(rad<=5.7)
    patches=[]
    for iy in range(2,n-2,5):
        for ix in range(2,n-2,5):
            sl=np.s_[iy-2:iy+3,ix-2:ix+3]
            if blank[sl].all():patches.append(((raw[sl]-z["sky_micro"]/Q)/precision[sl]).ravel())
    patches=np.array(patches);cov=np.cov(patches.T);eig=float(np.linalg.eigvalsh(cov)[-1])
    # The detector weights for the full-exposure sum are one throughout a rectangle.
    fy,hy,fx,hx=z["foot"];h=len(p)//2
    def exact_retention():
        fr=[float(v).as_integer_ratio() for v in k.flat];den=max(d for _,d in fr)
        vals=np.array([v*(den//d) for v,d in fr],dtype=object).reshape(len(p),len(p))
        pp=np.zeros((len(p)+1,len(p)+1),dtype=object);pp[1:,1:]=np.cumsum(np.cumsum(vals,0),1)
        lo=np.clip(fy-np.arange(n)+h,0,len(p));hi=np.clip(hy-np.arange(n)+h,0,len(p))
        l=np.clip(fx-np.arange(n)+h,0,len(p));r=np.clip(hx-np.arange(n)+h,0,len(p))
        a=pp[np.ix_(hi,r)]+pp[np.ix_(lo,l)]-pp[np.ix_(lo,r)]-pp[np.ix_(hi,l)]
        return float(int(a.min())/int(vals.sum())),int((a==0).sum()),int((a<0).sum())
    mn,zeros,neg=exact_retention()
    # Replace the covariance assumption by the worst possible correlations with the same marginal scales.
    rs=[]
    std_micro=np.maximum(np.floor(noise*Q)+2,z["noise_floor_micro"]).astype(np.int64)
    for y0,y1,x0,x1 in z["rectangles"]:
        size=(y1-y0)*(x1-x0)
        rs.append(math.ceil(4.5*int(std_micro[y0:y1,x0:x1].sum()))+size)
    worst={}
    for name,m in z["proofs"].items():
        margin=m["datum"]-m["sky_allowance"]-sum(abs(a)*r for a,r in zip(m["weights"],rs))
        worst[name]=margin/(10**5*Q)
    return dict(lens=z["lens"],band=z["band"],stamp_covariance_max_eigenvalue=eig,
                median_outer_pixel=float(np.median(raw[blank])),inner_pixels=int(inner.sum()),
                sparse_scene_pixels_above_six_sigma=int(((standardized>6)&inner).sum()),max_inner_sigma=float(standardized[inner].max()),
                full_array_column_min_signed=mn,full_array_zero_columns= zeros,full_array_negative_columns=neg,
                arbitrary_correlation_dual_margins_native=worst)

def main():
    allj=json.loads((OUT/"jwst.json").read_text())
    eq={(r["lens"],r["band"]):r for r in json.loads((OUT/"equal_colour.json").read_text()) if r["psf"]=="signed"}
    results=[measure(z,eq[z["lens"],z["band"]]) for z in allj]
    screen={}
    for folder in sorted(M25.iterdir()):
        if not folder.is_dir():continue
        entry=json.loads((folder/"result.json").read_text())
        screen[folder.name]=[entry.get(b+"_max_lensed_source_signal_to_noise_ratio") for b in JW]
    chosen=[k for k,v in screen.items() if all(x is not None and x>=10 for x in v)]
    if set(chosen)!={r["lens"] for r in allj}:raise ValueError("Sample mismatch")
    h=json.loads((OUT/"hst.json").read_text())["bands"]
    he=published_flux(h)
    out=dict(m25=results,snr_screen=screen,published_model=he)
    (OUT/"diagnostics.json").write_text(json.dumps(out,indent=2)+"\n")
    print(he)
    print("Blank covariance",[(z["band"],round(z["stamp_covariance_max_eigenvalue"],1)) for z in results])
    print("Individual pixel failures",[z["sparse_scene_pixels_above_six_sigma"] for z in results])
if __name__=="__main__":main()
