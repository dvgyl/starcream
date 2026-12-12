"""Find finite-field dual weights for the native COWLS detector images."""
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.optimize import linprog

from design import OUT,M25,LENSES,JW,Q,DEN,PQ,layout

def hashfile(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def lowmedian(a):
    v=np.sort(a,axis=None)
    return int(v[(len(v)-1)//2])

def rectangle(y,x,r):
    y0,y1,x0,x1=r
    return (y>=y0)&(y<y1)&(x>=x0)&(x<x1)

def sky_event(d,mask,n,band):
    s=3 if band=="F150W" else 6
    y,x=np.indices(d.shape); r2=((y-n//2)**2+(x-n//2)**2)*s*s
    outer=mask&(r2>=400**2)&(r2<=570**2)
    values=[]
    for iy in range(2,n-2,5):
        for ix in range(2,n-2,5):
            sy=slice(iy-2,iy+3);sx=slice(ix-2,ix+3)
            if outer[sy,sx].all():
                values.append(int(d[sy,sx].sum())//25)
    if len(values)<150: raise ValueError("Too few outer sky patches")
    values=np.array(values); sky=lowmedian(values)
    rho=(44478*lowmedian(abs(values-sky))+9999)//10000+2
    pixel=lowmedian(d[outer])
    floor=(14826*lowmedian(abs(d[outer]-pixel))+9999)//10000+2
    return sky,rho,floor,len(values)

def read_data(lens,band):
    p=M25/lens/band
    files=["data.fits","noise_map.fits","mask_extra_galaxies.fits","psf_71x71.fits","psf.fits","result/sie_model.results"]
    stamps={f:hashfile(p/f) for f in files};stamps["positions.json"]=hashfile(p.parent/"positions.json")
    raw,noise,mask,psf=[np.array(fits.getdata(p/f),dtype=float) for f in files[:4]]
    n=raw.shape[0]; valid=np.isfinite(raw)&np.isfinite(noise)&(noise>0)&(raw!=-99)
    y,x=np.indices(raw.shape); iy,ix=np.where(valid);foot=[int(iy.min()),int(iy.max()+1),int(ix.min()),int(ix.max()+1)]
    if not np.array_equal(valid,rectangle(y,x,foot)): raise ValueError("Exposure is not a rectangle")
    side=math.isqrt(psf.size)
    psf=psf.reshape(side,side)
    # Each FITS sample is a binary fraction. Preserve its exact value.
    fractions=[Fraction(float(v)) for v in psf.flat]
    positive=sum(max(v,0) for v in fractions); neg=-sum(min(v,0) for v in fractions)
    q=np.array([int(max(v,0)*PQ//positive) for v in fractions],np.int64).reshape(side,side)
    mass=int(q.sum())
    budget=math.ceil(neg/(positive-neg)*mass)+(PQ-mass)+2
    prefix=np.pad(np.cumsum(np.cumsum(q,axis=0),axis=1),((1,0),(1,0)))
    d=np.rint(raw*Q).astype(np.int64)
    sky,rho,floor,patches=sky_event(d,valid&(mask==0),n,band)
    sig=np.maximum(np.floor(noise*Q).astype(np.int64)+2,floor)
    sections,aps=layout(lens,band,n,foot)
    rows=[]; responses=[]; mix=[]; stats=[]
    fy0,fy1,fx0,fx1=foot; ys=np.arange(fy0,fy1); xs=np.arange(fx0,fx1)
    for y0,y1,x0,x1 in sections:
        lo=np.clip(y0-ys+side//2,0,side);hi=np.clip(y1-ys+side//2,0,side)
        le=np.clip(x0-xs+side//2,0,side);ri=np.clip(x1-xs+side//2,0,side)
        c=prefix[np.ix_(hi,ri)]-prefix[np.ix_(lo,ri)]-prefix[np.ix_(hi,le)]+prefix[np.ix_(lo,le)]
        count=(hi-lo)[:,None]*(ri-le)[None,:]
        responses.append(c.ravel()); mix.append(((count>0)&(count<side*side)).ravel())
        sl=np.s_[y0:y1,x0:x1]; size=(y1-y0)*(x1-x0)
        # Gaussian marginal tails, arbitrary correlation up to spectral norm nine.
        variance=int(np.sum(sig[sl]**2,dtype=np.int64))
        radius=(27*(math.isqrt(variance)+1)+1)//2+size
        rows.append([size,int(d[sl].sum())-size*sky,radius])
    resp=np.array(responses);mixed=np.array(mix)
    footprint_y,footprint_x=np.meshgrid(ys,xs,indexing="ij")
    # A symmetric foreground is zero where its reflected native cell is outside support.
    ry=2*(n//2)-footprint_y;rx=2*(n//2)-footprint_x
    reflect_ok=rectangle(ry,rx,foot)
    orig=np.flatnonzero(reflect_ok)
    mirror=((ry[reflect_ok]-fy0)*(fx1-fx0)+rx[reflect_ok]-fx0).astype(int)
    targets=[]
    for ap in aps:
        full=rectangle(footprint_y,footprint_x,ap["whole"])&(mask[fy0:fy1,fx0:fx1]==0)
        touch=rectangle(footprint_y,footprint_x,ap["touch"])
        targets.append((full.ravel(),touch.ravel()))
    info=dict(lens=lens,band=band,shape=n,foot=foot,rectangles=sections,apertures=aps,raw_sha256=stamps,
              neg_pixels=sum(v<0 for v in fractions),psf_side=side,negative_mass=float(neg/(positive-neg)),
              kernel_mass=mass,tv_budget=budget,sky_micro=sky,rho_micro=rho,noise_floor_micro=floor,
              sky_patches=patches,rows=rows,min_retained=int(resp[0].min()),
              min_retained_robust=int(np.min(resp[0]-budget*mixed[0])),invalid=int((~valid).sum()))
    return info,resp,mixed,orig,mirror,targets

def search(info,coeff,mix,orig,mirror,target,total=False):
    mass=info["kernel_mass"]; tv=info["tv_budget"]; rows=np.asarray(info["rows"],float)
    K=coeff/mass; E=mix*(tv/mass)
    n=K.shape[0]
    if total:
        a=np.zeros(n,dtype=np.int64)
        a[0]=-math.ceil(DEN*mass/info["min_retained_robust"])
        return a
    # Positive and negative detector weights enter as separate nonnegative variables.
    cost=np.r_[(rows[:,2]-rows[:,1])/Q,(rows[:,2]+rows[:,1])/Q,info["rho_micro"]/Q]
    fixed=np.r_[rows[:,0],-rows[:,0],-1.]
    other=np.r_[-rows[:,0],rows[:,0],-1.]
    sset=set(range(0,K.shape[1],max(1,K.shape[1]//38)))
    marked=np.flatnonzero(target)
    sset.update(marked[::max(1,len(marked)//30)])
    fset=set(range(0,len(orig),max(1,len(orig)//35)))
    best=np.zeros(n)
    for _ in range(45):
        si=sorted(sset); fi=sorted(fset)
        mk=K[:,si].T; me=E[:,si].T
        fm=(K[:,orig[fi]].T+K[:,mirror[fi]].T)/2.
        fe=(E[:,orig[fi]].T+E[:,mirror[fi]].T)/2.
        aa=np.r_[np.c_[mk+me,-mk+me,np.zeros(len(si))],np.c_[fm+fe,-fm+fe,np.zeros(len(fi))],fixed[None,:],other[None,:]]
        rhs=np.r_[target[si],np.zeros(len(fi)+2)]
        fit=linprog(cost,A_ub=aa,b_ub=rhs,bounds=[(0,8)]*(2*n)+[(0,None)],method="highs")
        if not fit.success: break
        best=fit.x[:n]-fit.x[n:2*n]
        proj=best@K+abs(best)@E
        sv=proj-target;fv=(proj[orig]+proj[mirror])*.5
        if max(float(sv.max()),float(fv.max()))<3e-7: break
        for arr,subset in [(sv,sset),(fv,fset)]:
            if arr.max()<=2e-7: continue
            # Add separated maxima as well as the worst boundary violations.
            add=np.argpartition(arr,-20)[-20:]
            subset.update(map(int,add[arr[add]>2e-7]))
    return np.rint(best*DEN).astype(np.int64)

def certify(info,c,mix,orig,mirror,target,a,total=False):
    mass=info["kernel_mass"];tv=info["tv_budget"]
    a=a.copy()
    def projection():
        nz=np.flatnonzero(a)
        if len(nz)==0: return np.zeros(c.shape[1],dtype=np.int64)
        return a[nz]@c[nz]+abs(a[nz])@mix[nz].astype(np.int64)*tv
    g=projection(); er=int((g-DEN*mass*target).max())
    fmax=0 if total else (int((g[orig]+g[mirror]).max())+1)//2
    excess=max(0,er,fmax)
    correction=(excess+info["min_retained_robust"]-1)//info["min_retained_robust"]
    a[0]-=correction
    g=projection()
    if np.any(g>DEN*mass*target) or (not total and np.any(g[orig]+g[mirror]>0)):
        raise ValueError("Integer repair failed")
    rows=info["rows"]; z=a.tolist()
    center=sum(v*r[1] for v,r in zip(z,rows))
    noise=sum(abs(v)*r[2] for v,r in zip(z,rows))
    sky=info["rho_micro"]*abs(sum(v*r[0] for v,r in zip(z,rows)))
    return dict(weights=z,repair=correction,datum=center,noise=noise,sky_allowance=sky,
                net_micro_weighted=center-noise-sky,foreground_max_twice=0 if total else int((g[orig]+g[mirror]).max()),
                source_max_slack=int((g-DEN*mass*target).max()))

def run():
    results=[]
    for lens in LENSES:
        for band in JW:
            info,c,mix,orig,mirror,targets=read_data(lens,band)
            records={}
            for name,target,tot in [("field_upper",-np.ones(c.shape[1],dtype=np.int64),True)]+[
                (label+"_"+side, (v[0].astype(np.int64) if side=="lower" else -v[1].astype(np.int64)),False)
                for label,v in zip(("A","B"),targets) for side in ("lower","upper")]:
                a=search(info,c,mix,orig,mirror,target,tot)
                entry=certify(info,c,mix,orig,mirror,target,a,tot)
                if name.endswith("upper") and (not any(entry["weights"]) or entry["net_micro_weighted"]>=0):
                    raise ArithmeticError("Missing finite upper witness")
                records[name]=entry
            info["proofs"]=records;results.append(info)
            print(lens,band,{n:round(k["net_micro_weighted"]/(DEN*Q),3) for n,k in records.items()},flush=True)
    (OUT/"jwst.json").write_text(json.dumps(results,indent=2)+"\n")

if __name__=="__main__":
    run()
