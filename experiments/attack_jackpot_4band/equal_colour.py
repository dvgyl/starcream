"""Find explicit scenes with the same aperture flux ratio in both bands."""
import json
import math
from fractions import Fraction as F

import numpy as np
from astropy.io import fits
from scipy.optimize import linprog

from design import OUT,M25,LENSES,JW,Q

def inside(y,x,b):
    y0,y1,x0,x1=b
    return (y>=y0)&(y<y1)&(x>=x0)&(x<x1)

def build(info,kind):
    lens,band=info["lens"],info["band"]; folder=M25/lens/band
    sy=info["psf_side"];p=fits.getdata(folder/"psf_71x71.fits").reshape(sy,sy).astype(float)
    if kind=="optical": p=np.maximum(p,0)
    p/=p.sum();summed=np.pad(np.cumsum(np.cumsum(p,axis=0),axis=1),((1,0),(1,0)))
    n=info["shape"];yy,xx=np.indices((n,n));mid=n//2
    # Use fine sampling near the measured objects, with additional points in the outer field.
    w=inside(yy,xx,info["foot"])&(((abs(yy-mid)<=65)&(abs(xx-mid)<=65)&(yy%2==0)&(xx%2==0))|((yy%24==0)&(xx%24==0)))
    bins=np.zeros((n,n),np.int8)
    for j,ap in enumerate(info["apertures"]):
        full=inside(yy,xx,ap["whole"]);touch=inside(yy,xx,ap["touch"])
        w&=~(touch&~full)
        bins[full]=j+1
    w &= fits.getdata(folder/"mask_extra_galaxies.fits")==0
    y,x=yy[w],xx[w]; groups=bins[w]
    cols=[]
    for y0,y1,x0,x1 in info["rectangles"]:
        lo,hi=np.clip(y0-y+sy//2,0,sy),np.clip(y1-y+sy//2,0,sy)
        le,ri=np.clip(x0-x+sy//2,0,sy),np.clip(x1-x+sy//2,0,sy)
        cols.append(summed[hi,ri]-summed[lo,ri]-summed[hi,le]+summed[lo,le])
    radius=10 if band=="F150W" else 5
    data=fits.getdata(folder/"data.fits")
    peak=max(1,(int(round(np.median(data[mid-1:mid+2,mid-1:mid+2])*Q))-info["sky_micro"])//8)
    rr=(yy-mid)**2+(xx-mid)**2
    h=np.maximum(0,radius**2-rr)**2
    fixed=(peak*h+radius**4//2)//radius**4
    hy,hx=np.where(fixed>0)
    host=[]
    for y0,y1,x0,x1 in info["rectangles"]:
        lo,hi=np.clip(y0-hy+sy//2,0,sy),np.clip(y1-hy+sy//2,0,sy)
        le,ri=np.clip(x0-hx+sy//2,0,sy),np.clip(x1-hx+sy//2,0,sy)
        host.append((summed[hi,ri]-summed[lo,ri]-summed[hi,le]+summed[lo,le])@fixed[hy,hx])
    return np.array(cols),y,x,groups,np.asarray(host),peak,radius

def solve(info,prep,ratio):
    coeff,y,x,groups,host,peak,radius=prep
    rows=np.array(info["rows"]); m=len(rows); rho=info["rho_micro"]/Q
    size,d,r=rows[:,0],(rows[:,1]-host)/Q,(rows[:,2]-2*rows[:,0])/Q
    mat=np.c_[coeff,size]
    # Minimize the maximum fraction of any admitted error radius.
    scales=np.maximum(r,1e-10)
    a=np.r_[np.c_[mat/scales[:,None],-np.ones(m)],np.c_[-mat/scales[:,None],-np.ones(m)]]
    b=np.r_[d/scales,-d/scales]
    p,q=ratio.numerator,ratio.denominator
    eq=np.r_[q*(groups==1).astype(int)-p*(groups==2),0.,0.][None,:]
    a=np.r_[a, np.r_[-(groups==2).astype(float),0.,0.][None,:]]
    fit=linprog(np.r_[np.zeros(len(x)+1),1.],A_ub=a,b_ub=np.r_[b,-.2],
                A_eq=eq,b_eq=[0.],bounds=[(0,None)]*len(x)+[(-rho,rho),(0,None)],method="highs")
    if not fit.success or fit.fun>=.997: return None
    counts=np.rint(fit.x[:-2]*Q).astype(np.int64)
    sums=[int(counts[groups==i].sum()) for i in (1,2)]
    unit=round((F(sums[0],p)+F(sums[1],q))/2)
    for group,total in [(1,p*unit),(2,q*unit)]:
        indices=np.flatnonzero(groups==group)
        k=indices[np.argmax(counts[indices])]
        counts[k]+=total-int(counts[indices].sum())
    if counts.min()<0: raise ValueError("Negative rounded flux")
    sky=round(fit.x[-2]*Q)
    worst=float(max(abs(coeff@counts+host+size*sky-rows[:,1])/(rows[:,2]-2*size)))
    if worst>=1: raise ValueError("Primal rounding failed")
    return dict(ratio=[p,q],host_peak_micro=peak,host_radius_pix=radius,sky_shift_micro=sky,points=[[int(y[k]),int(x[k]),int(counts[k])] for k in np.flatnonzero(counts)],
                totals_micro=[p*unit,q*unit],max_error_fraction=worst)

def run():
    data=json.loads((OUT/"jwst.json").read_text());out=[]
    for lens in LENSES:
        records=[v for v in data if v["lens"]==lens]
        for kind in ("signed","optical"):
            matrices=[build(z,kind) for z in records]
            for ratio in map(F,["1","1/2","2","1/3","3","1/4","4","2/3","3/2"]):
                solutions=[solve(v,m,ratio) for v,m in zip(records,matrices)]
                if all(solutions): break
            if not all(solutions):
                print(lens,kind,"no equal-colour witness",flush=True);continue
            for info,w in zip(records,solutions):
                out.append(dict(lens=lens,band=info["band"],psf=kind,**w))
            print(lens,kind,str(ratio),[round(v["max_error_fraction"],3) for v in solutions],flush=True)
    (OUT/"equal_colour.json").write_text(json.dumps(out,indent=2)+"\n")
if __name__=="__main__":
    run()
