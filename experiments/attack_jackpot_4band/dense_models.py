"""Prepare compact witnesses for fits to the full native pixel arrays."""
import json
import math
import zlib
from fractions import Fraction as F
import numpy as np
from astropy.io import fits
from scipy.signal import fftconvolve
from design import OUT,M25,Q,grid

def model(sc,info,kind):
    lens,band=sc["lens"],sc["band"];n=info["shape"];mid=n//2
    raw,noise,mask,k=[np.asarray(fits.getdata(M25/lens/band/(s+".fits")),float) for s in ("data","noise_map","mask_extra_galaxies","psf_71x71")]
    filename=lens+"_"+band+".u32le.zlib"
    src=np.frombuffer(zlib.decompress((OUT/"dense_scenes"/filename).read_bytes()),dtype="<u4").reshape(n,n).astype(np.int64)
    y,x=np.indices((n,n));side=info["psf_side"];h=side//2
    R=10 if band=="F150W" else 5;peak=max(1,(round(np.median(raw[mid-1:mid+2,mid-1:mid+2])*Q)-info["sky_micro"])//8)
    rr=np.maximum(0,R**2-(y-mid)**2-(x-mid)**2)
    img=src+(peak*rr**2+R**4//2)//R**4
    ks=[F(float(t)) for t in k.flat];den=max(t.denominator for t in ks)
    ints=np.array([int(v*den) if kind=="signed" else max(0,int(v*den)) for v in ks],dtype=object).reshape(side,side)
    mass=int(ints.sum());pref=np.zeros((side+1,side+1),dtype=object)
    pref[1:,1:]=np.cumsum(np.cumsum(ints,axis=0),axis=1)
    approx=fftconvolve(img,np.asarray(ints,float)/mass,mode="same")+sc["sky_micro"]
    obs=np.rint(raw*Q).astype(np.int64);sig=np.maximum(np.floor(noise*Q).astype(np.int64)+2,info["noise_floor_micro"])
    valid=(noise>0)&(raw!=-99)&(mask==0)&np.isfinite(raw)
    score=np.where(valid,abs(approx-obs)/(6*sig-1),-1.)
    iy,ix=map(int,np.unravel_index(np.argmax(score),score.shape))
    def pixel_value():
        value=mass*sc["sky_micro"]
        for a in range(max(0,iy-h),min(n,iy+h+1)):
            for b in range(max(0,ix-h),min(n,ix+h+1)):
                value+=int(img[a,b])*int(ints[iy-a+h,ix-b+h])
        return value
    rates=[pixel_value()];data=[int(obs[iy,ix])*mass];rads=[(6*int(sig[iy,ix])-1)*mass]
    errors=[]
    for rect,(count,d,r) in zip(info["rectangles"],info["rows"]):
        y0,y1,x0,x1=rect
        errors.append(abs(approx[y0:y1,x0:x1].sum()-d-count*info["sky_micro"])/(r-2*count))
    j=int(np.argmax(errors));y0,y1,x0,x1=info["rectangles"][j]
    count,d,r=info["rows"][j];total=mass*count*sc["sky_micro"]
    for yy in range(max(0,y0-h),min(n,y1+h)):
        a,b=max(0,y0-yy+h),min(side,y1-yy+h)
        for xx in range(max(0,x0-h),min(n,x1+h)):
            lo,hi=max(0,x0-xx+h),min(side,x1-xx+h)
            total+=int(img[yy,xx])*int(pref[b,hi]+pref[a,lo]-pref[b,lo]-pref[a,hi])
    rates.append(total);data.append((d+count*info["sky_micro"])*mass);rads.append((r-2*count)*mass)
    centers,half,_,cell,s=grid(lens,band);step=int(s/cell);sums=[]
    for cy,cx in centers:
        area=np.ones((n,n),dtype=np.int64)
        for arr,center in ((y,cy),(x,cx)):
            lo=(2*(arr-mid)-1)*step
            area*=np.maximum(0,np.minimum(lo+2*step,2*(center+half))-np.maximum(lo,2*(center-half)))
        sums.append(int((area*src).sum()))
    p,q=sc["ratio"];defect=q*sums[0]-p*sums[1]
    key=f"{lens}_{band}_pixels_{kind}"
    physical=dict(experiment="m25_pixels",lens=lens,band=band,psf=kind,raw_sha256=info["raw_sha256"],
                  scene_sha256=sc["sha256"],sky_micro=sc["sky_micro"],ratio=sc["ratio"],
                  retained_pixel_yx=[iy,ix],retained_rectangle=j)
    m=dict(kind="lifted-linear-v1",domain=key,physical=physical,primal_exact=True,error_set="box",epsilon="0",
           v=["0"],nonnegative=[True],A=[[str(z)] for z in rates],d=list(map(str,data)),radii=list(map(str,rads)),
           B=[["1"],["-1"],[str(defect)],[str(-defect)],[str(-sums[1])]],g=["1","-1","0","0","-1"])
    return key,m,dict(kind="feasible",x=["1"],x_denominator="1")
