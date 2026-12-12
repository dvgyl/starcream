"""Measure count rates, fit foreground light, and compare the two Einstein rings."""
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import nnls, minimize
from PIL import Image, ImageDraw, ImageFont

OUT = Path(__file__).resolve().parent
DATA = OUT.parent / "frontier_scout/jackpot_hst_cutouts"
BANDS = ("F336W","F438W","F814W","F160W")
HOSTS = ("circular","elliptical","m34","m134")
Y,X = np.indices((150,150))
SCALE = 1000000
DL = 1136.8 * 3.085677581491367e22
C = 299792458.
L_SUN = 3.828e26

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def dump(name, data):
    (OUT/name).write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")

def mask_at(c, radius=8.5):
    return (X-c[0])**2+(Y-c[1])**2 <= radius**2

def controls(center):
    return [[round(center[0]+r*math.cos(k*math.pi/4)),round(center[1]+r*math.sin(k*math.pi/4))]
            for r in (15,67) for k in range(8)
            if 9 <= round(center[0]+r*math.cos(k*math.pi/4)) <= 140
            and 9 <= round(center[1]+r*math.sin(k*math.pi/4)) <= 140]

def core(im,xy):
    x,y=xy
    restriction=mask_at(xy,3)
    u,v=X[restriction]-x,Y[restriction]-y
    p=np.linalg.lstsq(np.stack([u*u,u*v,v*v,u,v,np.ones(len(v))],axis=1),im[restriction],rcond=None)[0]
    return (np.array(xy)-np.linalg.solve([[2*p[0],p[1]],[p[1],2*p[2]]],p[3:5])).tolist()

def arc_shift(first, second):
    ref=gaussian_filter(first,1)-gaussian_filter(first,5)
    mov=gaussian_filter(second,1)-gaussian_filter(second,5)
    r=np.hypot(X-70,Y-79)
    domain=(r>=24)&(r<=50)
    y,x=Y[domain],X[domain]
    a=ref[domain]; a=(a-a.mean())/a.std()
    def loss(off):
        vals=map_coordinates(mov,[y+off[1],x+off[0]],order=1)
        return -np.mean(a*(vals-vals.mean()))/vals.std()
    best=min(([x,y] for x in range(-8,9,2) for y in range(-8,9,2)),key=loss)
    fit=minimize(loss,best,method="Nelder-Mead",options={"initial_simplex":[best,[best[0]+.4,best[1]],[best[0],best[1]+.4]]})
    return dict(offset_xy=fit.x.tolist(),correlation=float(-fit.fun))

def basis(center,host):
    dx,dy=(X-center[0])/25.,(Y-center[1])/25.
    th=np.arctan2(dy,dx)
    atoms=[(0.,1.,0.,0,0.)]; mats=[np.ones_like(dx)]
    shapes=[(1.,0.)] if host=="circular" else [(.68,-30.),(.84,35.),(.98,0.)]
    for q,pa in shapes:
        ca,sa=np.cos(np.deg2rad(pa)),np.sin(np.deg2rad(pa))
        r2=(dx*ca+dy*sa)**2+((-dx*sa+dy*ca)/q)**2
        for width in (.07,.16,.32,.60,1.05,1.8,3.2):
            g=np.exp(-.5*r2/width**2)
            mats.append(g); atoms.append((width,q,pa,0,0.))
            if q==.84 and .31<=width<=1.81:
                harmonics={"elliptical":(),"m34":(3,4),"m134":(1,3,4)}[host]
                for m in harmonics:
                    for phase in (0.,90.,180.,270.):
                        mats.append(g*(1+.35*np.cos(m*th-np.deg2rad(phase))))
                        atoms.append((width,q,pa,m,phase))
    return atoms,np.stack(mats,axis=-1)

def fit_host(im, center, host, hold):
    rr=np.hypot(X-center[0],Y-center[1])/25.
    use=((rr<.95)|((rr>1.77)&(rr<1.86))|(rr>2.44))&(rr<3.48)&((X+2*Y)%4==0)
    for c in hold: use &= ~mask_at(c)
    atoms,design=basis(center,host)
    # Fit the extended foreground outside both rings and all validation apertures.
    a=design[use]; d=im[use]; w=np.ones(d.size)
    for _ in range(4):
        scale=np.maximum(np.linalg.norm(a*w[:,None],axis=0),1e-15)
        weights=nnls((a*w[:,None])/scale,d*w,maxiter=5000)[0]/scale
        residual=d-a@weights
        s=max(1e-8,1.4826*np.median(np.abs(residual-np.median(residual))))
        w=np.minimum(1.,np.sqrt(1.5*s/np.maximum(abs(residual),1e-11)))
    active=weights>1e-12
    # Define an explicit detector template at the native sampling.
    params=[[*atoms[i],float(weights[i])] for i in np.flatnonzero(active)]
    pred=np.sum(design[:,:,active]*weights[active],axis=-1)
    return pred,dict(atoms=params,fit_pixels=int(use.sum()),training_mad=float(s))

def phot(band):
    p=next(DATA.glob("*_"+band.lower()+".fits"))
    with fits.open(p) as h:
        ph,sh=h[0].header,h["SCI"].header
        im=h["SCI"].data.astype(float); wht=h["WHT"].data
        cal=sh["PHOTFLAM"]*sh["PHOTPLAM"]**2/2.99792458e18*1e29
        keys="BUNIT PHOTFLAM PHOTFNU PHOTPLAM CRPIX1 CRPIX2 CRVAL1 CRVAL2 CD1_1 CD1_2 CD2_1 CD2_2 CTYPE1 CTYPE2 WCSNAME ORIENTAT RMS_RA RMS_DEC".split()
        z={k:sh[k] if k in sh else None for k in keys}
        z.update(exptime=ph["EXPTIME"],sha256=digest(p),file=p.name,extensions=[x.name for x in h],
                 shape=list(im.shape),weight_range=[float(wht.min()),float(wht.max())],
                 valid=int((np.isfinite(im)&(wht>0)).sum()),uJy_per_rate=cal,
                 ab_zeropoint=2.5*math.log10(3631e6/cal))
        return im,WCS(sh),z

def input_model(im, meta, center, target, templates, hold):
    raw=np.rint(im*SCALE).astype(np.int64)
    ap=mask_at(target)
    r2=(X-center[0])**2+(Y-center[1])**2
    edge=np.sort(raw[(r2>=65**2)&(r2<=75**2)])
    order=lambda pct:int(edge[(len(edge)-1)*pct//100])
    # Round outward. Use the larger of sky scatter and a source shot-noise scale.
    sig=max((order(84)-order(16)+1)//2,math.ceil(math.sqrt(max(0,int(raw[ap].max()))*SCALE/meta["exptime"])))
    n=int(ap.sum()); total=int(raw[ap].sum()); error=n*(6*sig+1)
    out=dict(center_xy=list(center),target_xy=list(target),radius_pix=8.5,pixels=n,
             datum_micro=total,scale_micro=sig,error_micro=error,free_upper_micro=total+error+n*sig,
             holdout_xy=hold,hosts={},edge_median_rate=order(50)/SCALE)
    lows=[]; highs=[]
    for host,pred in templates.items():
        z=np.rint(pred*SCALE).astype(np.int64)
        forecast=int(z[ap].sum())
        err=max(abs(int((raw-z)[mask_at(c)].sum())) for c in hold)
        out["hosts"][host]=dict(predicted_micro=forecast,holdout_max_micro=err,
                                 residual_rate=(total-forecast)/SCALE)
        lows.append(forecast-err);highs.append(forecast+err)
    out["host_interval_micro"]=[min(lows),max(highs)]
    out["host_upper_micro"]=min(out["free_upper_micro"],total+error-min(lows))
    out["excess_lower_micro"]=max(0,total-error-max(highs))
    return out

def ring_stats(images, centers, rates, templates):
    # The comparison uses equal-area, fixed sky sectors after approximate PSF matching.
    # A common extra blur reduces sensitivity to the unknown detailed PSFs.
    out={}
    for band,im in images.items():
        cx,cy=centers[band]; dx,dy=X-cx,Y-cy; r=np.hypot(dx,dy)/25
        phi=(np.arctan2(-dx,dy)*180/np.pi)%360
        out[band]={}
        for host,pred in templates[band].items():
            residual=gaussian_filter(im-pred,3.)*rates[band]
            ro={}
            for name,lo,hi in [("inner",1.20,1.65),("outer",1.88,2.25)]:
                sectors=[]
                for k in range(12):
                    m=(r>=lo)&(r<hi)&(phi>=30*k)&(phi<30*(k+1))
                    sectors.append(float(residual[m].mean()))
                sel=(r>=lo)&(r<hi)
                ro[name]=dict(sector_mean_uJy=sectors,total_uJy=float(residual[sel].sum()),pixels=int(sel.sum()))
            out[band][host]=ro
    return out

def run():
    planes={b:phot(b) for b in BANDS}; images={b:v[0] for b,v in planes.items()}
    reg=json.loads((OUT/"registration.json").read_text())
    cross={b:reg["ballard"]["panels"][b]["solutions"][0]["target_xy"] for b in ("F336W","F814W")}
    uv_delta=np.subtract(cross["F336W"],cross["F814W"])
    blue=arc_shift(images["F336W"],images["F438W"])
    ir=arc_shift(images["F814W"],images["F160W"])
    redcent={b:core(images[b],[67,82]) for b in ("F814W","F160W")}
    ir_delta=np.subtract(redcent["F160W"],redcent["F814W"])
    moves={"F814W":[0.,0.],"F336W":uv_delta,"F438W":uv_delta+blue["offset_xy"],"F160W":ir_delta}
    centers={b:np.rint(np.array([67,82])+v).astype(int).tolist() for b,v in moves.items()}
    targets={b:np.rint(np.array([53,108])+v).astype(int).tolist() for b,v in moves.items()}
    host_desc={}; templates={}; bands={}
    for b,(im,w,meta) in planes.items():
        center,target=centers[b],targets[b]
        hold=controls(center); predictions={}; parms={}
        for host in HOSTS:
            predictions[host],parms[host]=fit_host(im,center,host,hold)
        host_desc[b]=dict(center_xy=center,models=parms)
        templates[b]=predictions
        ob=input_model(im,meta,center,target,predictions,hold)
        ob["wcs_target_deg"]=[float(v) for v in w.pixel_to_world_values(*target)]
        ob["wcs_host_deg"]=[float(v) for v in w.pixel_to_world_values(*center)]
        ob["sensitivity"]={}
        for name,delta,rad in [("compact",[0,0],5.5),("published_cross",[-2,-1],5.5),("he_peak",[2,2],5.5),("suggested_NW",[26,7],5.5)]:
            q=mask_at(np.array(target)+delta,rad); ob["sensitivity"][name]=dict(pixels=int(q.sum()),residual_uJy={h:float((im-f)[q].sum()*meta["uJy_per_rate"]) for h,f in predictions.items()})
        bands[b]=dict(header=meta,aperture=ob)
    other=next((OUT.parents[1]/"datasets/jackpot").glob("*f814w.fits"))
    a=fits.getdata(other,"SCI"); h=fits.getheader(other,"SCI"); ref=planes["F814W"][2]
    dx=round(h["CRPIX1"]-ref["CRPIX1"]);dy=round(h["CRPIX2"]-ref["CRPIX2"])
    meta_other=dict(sha256=digest(other),shape=list(a.shape),crop_offset_xy=[dx,dy],
                    max_abs_rate_difference=float(np.max(abs(a[dy:dy+150,dx:dx+150]-images["F814W"]))))
    rings=ring_stats(images,centers,{b:planes[b][2]["uJy_per_rate"] for b in BANDS},templates)
    dump("foreground.json",host_desc)
    dump("hst.json",dict(bands=bands,centroid_red_xy=redcent,uv_to_blue=blue,red_to_ir_arc=ir,
                         shift_xy={b:list(v) for b,v in moves.items()},wide_f814w=meta_other,rings=rings))
    # All panels have north at the top and east at the left.
    sheet=Image.new("RGB",(4*260,2*260+42),"white"); draw=ImageDraw.Draw(sheet)
    for j,b in enumerate(BANDS):
        for i,data in enumerate([images[b],images[b]-templates[b]["m134"]]):
            lo,hi=np.percentile(data,[12,99.75])
            stretch=np.arcsinh(4*np.maximum(0,(data-lo)/(hi-lo)))/np.arcsinh(4)
            pix=Image.fromarray(np.uint8(255*stretch.clip(0,1))[::-1]).resize((255,255))
            sheet.paste(pix,(j*260,24+i*260)); cx,cy=targets[b]; xx=j*260+(cx+.5)*255/150; yy=24+i*260+(149.5-cy)*255/150
            rad=8.5*255/150;draw.ellipse((xx-rad,yy-rad,xx+rad,yy+rad),outline=(255,174,40),width=2)
        draw.text((j*260+5,5),b,fill="black")
    draw.text((6,545),"Top row shows science images. Bottom row shows foreground residuals. Orange circles mark the aperture. Each panel has its own intensity scale.",fill="black")
    sheet.save(OUT/"jackpot.png")
    for b in BANDS:
        m=bands[b]["aperture"]; k=bands[b]["header"]["uJy_per_rate"]
        print(b,centers[b],targets[b],np.round(np.array([m["free_upper_micro"],m["host_upper_micro"],m["excess_lower_micro"]])*k/SCALE,4),
              [round(z["residual_rate"]*k,3) for z in m["hosts"].values()])
if __name__=="__main__":
    run()
