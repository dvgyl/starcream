"""Write the integer models and witnesses found on the telescope data."""
import hashlib
import json
import math
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from astropy.io import fits

from design import OUT,M25,HST,HB,Q,DEN

CERTS=OUT/"certificates"
HOSTCASE=("free","host_union","circular","elliptical","m34","m134")

def serial(vec): return list(map(str,vec))
def dump(path,doc): path.write_text(json.dumps(doc,separators=(",",":"),allow_nan=False)+"\n")
def base(key,phys,v,a,d,r,b,g,pos):
    return dict(kind="lifted-linear-v1",domain=key,physical=phys,error_set="box",epsilon="0",
                v=serial(v),A=[serial(row) for row in a],d=serial(d),radii=serial(r),
                B=[serial(row) for row in b],g=serial(g),nonnegative=pos)
def lower(w,lam,num):
    return dict(kind="lower",w=serial(w),multipliers=serial(lam),claim=[str(num),"1"])
def put(key,m,c,listing):
    a=CERTS/(key+".model.json");b=CERTS/(key+".certificate.json")
    dump(a,m);c=dict(schema="StarcreamCertificate/v1",model_sha256=hashlib.sha256(a.read_bytes()).hexdigest(),**c);dump(b,c)
    listing.append(dict(id=key,model=str(a.relative_to(OUT)),certificate=str(b.relative_to(OUT))))

def hst(rows,listing):
    for band in HB:
        meta=rows[band]["header"];a=rows[band]["aperture"]
        hdr=fits.getheader(HST/meta["file"],"SCI")
        flam=F(hdr.cards["PHOTFLAM"].image[10:].split("/")[0].strip())
        wl=F(hdr.cards["PHOTPLAM"].image[10:].split("/")[0].strip())
        f=flam*wl**2*10**29/2997924580000000000
        for group in HOSTCASE:
            g0=-a["pixels"]*a["scale_micro"];g1=None
            if group=="host_union":
                g0=max(g0,a["host_interval_micro"][0]);g1=a["host_interval_micro"][1]
            elif group!="free":
                z=a["hosts"][group]; g0=max(g0,z["predicted_micro"]-z["holdout_max_micro"])
                g1=z["predicted_micro"]+z["holdout_max_micro"]
            for side in (("lower","upper","excess_lower","dark_feasible","red_feasible") if group=="host_union" else (("lower","upper") if group=="free" else ("upper",))):
                key=f"jackpot_{band}_{group}_{side}"
                phys=dict(experiment="hst",band=band,foreground=group,side=side,sha256=meta["sha256"],center_xy=a["center_xy"],target_xy=a["target_xy"],
                          radius_half_pixels=17,micro_per_rate=Q,rate_to_uJy=serial([f.numerator,f.denominator]))
                data=a["datum_micro"]-g0;error=a["error_micro"]
                B=[] if g1 is None else [[0,0,1]];G=[] if g1 is None else [g1-g0]
                sat=0
                if side=="red_feasible":
                    target_nJy={"F336W":182,"F438W":267,"F814W":676,"F160W":1786}[band]
                    sat=round(F(target_nJy*Q,1000)/f)
                    B.extend([[1,0,0],[-1,0,0]]);G.extend([sat,-sat])
                elif side=="dark_feasible":
                    B.append([1,0,0]);G.append(0)
                v=([-1,0,0] if side=="upper" else ([1,1,0] if side=="excess_lower" else [1,0,0]))
                m=base(key,phys,v,[[1,1,1]],[data],[error],B,G,[True]*3)
                w=0;lam=[0]*len(G);val=0
                if side=="upper":w=-1;val=-(data+error)
                if side=="excess_lower" and data-error-G[0]>0: w=1;lam=[1];val=data-error-G[0]
                c=lower([w],lam,val)
                if side.endswith("_feasible"):
                    m["primal_exact"]=True
                    # Reserve one micro-unit per pixel for the conversion of FITS rates.
                    m["radii"]=[str(error-2*a["pixels"])]
                    h=min(max(0,data-sat),G[0]);src=max(0,data-sat-h)
                    c=dict(kind="feasible",x=serial([sat,src,h]),x_denominator="1")
                put(key,m,c,listing)

def dual(info,listing):
    for side,p in info["proofs"].items():
        key=info["lens"]+"_"+info["band"]+"_"+side
        sign=-1 if side.endswith("upper") else 1
        ph=dict(experiment="m25_dual",lens=info["lens"],band=info["band"],side=side,raw_sha256=info["raw_sha256"],
                native_flux_scale=Q*DEN,weights=p["weights"])
        m=base(key,ph,[sign,0],[[sign,-1]],[p["datum"]],[p["noise"]+p["sky_allowance"]],[],[],[True,True])
        active=int(sign<0 or p["net_micro_weighted"]>0)
        put(key,m,lower([active],[],active*p["net_micro_weighted"]),listing)

def primal(info,w,listing):
    lens,band,kind=w["lens"],w["band"],w["psf"];key=f"{lens}_{band}_equal_{kind}"
    ker=fits.getdata(M25/lens/band/"psf_71x71.fits").reshape(info["psf_side"],-1)
    v=[F(float(t)) for t in ker.flat]
    denominator=max(t.denominator for t in v)
    if kind=="optical":v=[max(t,0) for t in v]
    raw=np.array([int(t*denominator) for t in v],dtype=object).reshape(ker.shape)
    prefix=np.pad(np.cumsum(np.cumsum(raw,axis=0),axis=1),((1,0),(1,0)))
    mass=int(raw.sum());side=len(raw);mid=info["shape"]//2;coords=w["points"]
    group=[]
    for y,x,_ in coords:
        match=0
        for j,ap in enumerate(info["apertures"]):
            b=ap["whole"]
            if b[0]<=y<b[1] and b[2]<=x<b[3]: match=j+1
        group.append(match)
    radius=w["host_radius_pix"];peak=w["host_peak_micro"]
    hh=[(mid+y,mid+x,(peak*(radius**2-y*y-x*x)**2+radius**4//2)//radius**4)
        for y in range(-radius,radius+1) for x in range(-radius,radius+1) if y*y+x*x<radius**2]
    a=[];d=[];r=[]
    for box,(count,datum,rad) in zip(info["rectangles"],info["rows"]):
        def response(y,x):
            y0,y1,x0,x1=[max(0,min(side,v-j+side//2)) for v,j in zip(box,(y,y,x,x))]
            return int(prefix[y1,x1])-int(prefix[y0,x1])-int(prefix[y1,x0])+int(prefix[y0,x0])
        a.append([response(y,x) for y,x,_ in coords]+[count*mass])
        d.append(datum*mass-sum(t*response(y,x) for y,x,t in hh))
        r.append((rad-2*count)*mass)
    p,q=w["ratio"];ratio=[q if k==1 else -p if k==2 else 0 for k in group]+[0]
    pedestal=[0]*len(coords)+[1]
    B=[pedestal,[-t for t in pedestal],ratio,[-t for t in ratio],[-int(k==2) for k in group]+[0]]
    G=[info["rho_micro"]]*2+[0,0,-Q//10]
    ph=dict(experiment="m25_equal",lens=lens,band=band,psf=kind,raw_sha256=info["raw_sha256"],point_yx=[c[:2] for c in coords],
            ratio=[p,q],host_peak_micro=peak,host_radius_pix=radius,native_flux_scale=Q)
    n=len(pedestal);m=base(key,ph,[0]*n,a,d,r,B,G,[True]*(n-1)+[False]);m["primal_exact"]=True
    put(key,m,dict(kind="feasible",x=serial([c[2] for c in coords]+[w["sky_shift_micro"]]),x_denominator="1"),listing)

def main():
    CERTS.mkdir(exist_ok=True);entries=[]
    hst(json.loads((OUT/"hst.json").read_text())["bands"],entries)
    data=json.loads((OUT/"jwst.json").read_text());idx={(z["lens"],z["band"]):z for z in data}
    for z in data: dual(z,entries)
    for w in json.loads((OUT/"equal_colour.json").read_text()): primal(idx[w["lens"],w["band"]],w,entries)
    from dense_models import model as dense_model
    for scene in json.loads((OUT/"dense.json").read_text()):
        for kind in ("signed","optical"):
            key,m,c=dense_model(scene,idx[scene["lens"],scene["band"]],kind)
            put(key,m,c,entries)
    dump(OUT/"manifest.json",dict(certificates=entries))
    print(len(entries),"pairs")
if __name__=="__main__":
    main()
