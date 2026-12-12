"""Read a bounded byte range of public CamSpec data and test primary peak smoothing."""
import hashlib
import io
import json
import struct
import zlib
from urllib.request import Request,urlopen

import camb
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares,brentq

from observations import HERE
from physics import build,box,save_json
from response import key

URL="https://github.com/CobayaSampler/planck_native_data/releases/download/v1/CamSpec_NPIPE.zip"
SIZE=85421478
RANGE_HASH={85267649:"f4fd0250a809c5170ef59f09437720f3c225be8c6133b2726b489c6322b5c7c5",
            85267817:"18bffb41fb212369c88bd0caf21ffe421333b79810de2d46e368cd8ab071e16c",
            194471:"9c46ec42c1b00334718679242d23a8498879da5547c059678d66b49011f42fd7"}


def fetch(start,end,log):
    req=Request(URL,headers={"Range":f"bytes={start}-{end}","User-Agent":"Starcream-PR4-check"})
    with urlopen(req,timeout=40) as res:
        if res.status!=206 or res.headers["Content-Range"]!=f"bytes {start}-{end}/{SIZE}":
            raise RuntimeError("The release does not support the requested byte range.")
        blob=res.read(end-start+2)
    if len(blob)!=end-start+1:
        raise RuntimeError("A release range is incomplete.")
    digest=hashlib.sha256(blob).hexdigest()
    if digest!=RANGE_HASH[start]: raise ValueError("The CamSpec release range has changed.")
    log.append(dict(start=start,end=end,sha256=digest))
    return blob


def member(data,complete=True):
    h=struct.unpack_from("<4s5H3I2H",data)
    assert h[0]==b"PK\x03\x04" and h[3]==8
    p=30+h[-2]+h[-1]
    plain=zlib.decompressobj(-15).decompress(data[p:p+h[7]])
    if complete and zlib.crc32(plain)!=h[6]:
        raise RuntimeError("The released ZIP member fails its checksum.")
    return plain


def release():
    path=HERE/"pr4_143_bands.npz"
    if path.exists():
        source=json.loads((HERE/"pr4_source.json").read_text())
        if hashlib.sha256(path.read_bytes()).hexdigest()!=source["product_sha256"]:
            raise ValueError("The PR4 bandpower product has changed.")
        return
    log=[]
    ranges=member(fetch(85267649,85267816,log)).decode().splitlines()
    spec=np.loadtxt(io.BytesIO(member(fetch(85267817,85324613,log))))
    # The official covariance is a symmetric, row-major float32 array. Only
    # complete rows for the 143-GHz auto-spectrum enter the covariance submatrix.
    block=member(fetch(194471,194471+18_000_000-1,log),complete=False)
    ext=[tuple(map(int,s.split()[1:])) for s in ranges]
    n=sum(b-a+1 for a,b in ext)
    offset=ext[0][1]-ext[0][0]+1
    rows=len(block)//(4*n)
    first=ext[1][0]; length=min(ext[1][1]-first+1,rows-offset)
    if length<120:
        raise RuntimeError("The partial download has too few 143-GHz covariance rows.")
    # Equal-weight, 25-multipole bands fully contained in the valid submatrix.
    length=(length//25)*25
    raw=np.frombuffer(block,dtype="<f4",count=rows*n).reshape(rows,n)
    cov=raw[offset:offset+length,offset:offset+length].astype(float)
    if not np.allclose(cov,cov.T,rtol=2.e-5,atol=2.e-5):
        raise ValueError("The extracted covariance fails symmetry.")
    bandcov=cov.reshape(length//25,25,length//25,25).mean(axis=(1,3))
    np.linalg.cholesky(bandcov)
    y=spec[first:first+length,1].reshape(-1,25).mean(axis=1)
    np.savez_compressed(path,y=y,cov=bandcov,ells=np.arange(first,first+length))
    save_json("pr4_source.json",dict(url=URL,release_bytes=SIZE,transferred=sum(v["end"]-v["start"]+1 for v in log),
          range_sha256=log,channel="143x143 TT",multipoles=[first,first+length-1],bins=len(y),width=25,
          available_covariance_rows=rows,covariance_order=n,product_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))


def measure(available=False):
    release()
    with np.load(HERE/"pr4_143_bands.npz") as a:
        y,cov,ell=a["y"],a["cov"],a["ells"]
    chol=np.linalg.cholesky(cov)
    prof=json.loads((HERE/"summary.json").read_text())["profiles"]
    out=json.loads((HERE/"pr4_check.json").read_text()) if (HERE/"pr4_check.json").exists() else []
    for fam,b in (("LCDM","NO"),("LCDM","IO"),("crossing","IO")):
        k=key(fam,"Dovekie","fixed","prior054")
        if available and k not in prof: continue
        if any(v["family"]==fam and v["branch"]==b and "foreground_cap_200" in v for v in out): continue
        out=[v for v in out if (v["family"],v["branch"])!=(fam,b)]
        row=prof[k]["branches"][b]
        x=np.clip(row["x"],*box(fam))
        p,_=build(x,fam,b,row["m0"])
        p.set_for_lmax(4000,lens_output_margin=1250,lens_potential_accuracy=4,nonlinear=True)
        p.NonLinearModel.set_params(halofit_version="mead2016")
        bg=camb.get_results(p)
        grid=np.linspace(0,4,17)
        def sky(a):
            return bg.get_partially_lensed_cls(a,lmax=int(ell[-1]),CMB_unit="muK")[ell,0].reshape(-1,25).mean(axis=1)
        cubic=CubicSpline(grid,np.array([sky(a) for a in grid]))
        chk=sky(1.125)-cubic(1.125)
        def fixed(a,cap=50.):
            def residual(z):
                amp,tilt,cal=z
                fg=amp*(ell/1500.)**tilt
                v=(cubic(a)+fg.reshape(-1,25).mean(axis=1))/(1+.0025*cal)**2-y
                return np.r_[solve_triangular(chol,v,lower=True),cal]
            fits=[least_squares(residual,[v,n,0.],bounds=([0,0,-15],[cap,5,15]),ftol=2.e-11,xtol=2.e-11)
                  for v,n in [(10,1),(1,.05),(25,3.)]]
            best=min(fits,key=lambda res:res.cost)
            return 2*best.cost,best.x
        from scipy.optimize import minimize_scalar
        tested=np.linspace(0,4,25)
        values=np.array([fixed(a)[0] for a in tested])
        i=int(np.argmin(values))
        sol=minimize_scalar(lambda a:fixed(a)[0],bounds=(tested[max(0,i-1)],tested[min(len(tested)-1,i+1)]),method="bounded")
        best=min([float(tested[i]),float(sol.x)],key=lambda a:fixed(a)[0])
        score,params=fixed(best)
        def delta(a):return fixed(a)[0]-score-1
        interval=[float(brentq(delta,0,best)) if best>0 and delta(0)>0 else None,
                  float(brentq(delta,best,4)) if best<4 and delta(4)>0 else None]
        wider=minimize_scalar(lambda a:fixed(a,200.)[0],bounds=(0.,4.),method="bounded")
        wide_chi,wide_fg=fixed(wider.x,200.)
        out.append(dict(family=fam,branch=b,foreground_cap_200={"Alens":float(wider.x),"chi2":float(wide_chi),
                        "amplitude":float(wide_fg[0])},reference=key(fam,"Dovekie","fixed","prior054"),
                        bins=len(y),Alens=float(best),delta1_interval=interval,chi2=float(score),
                        physical_minus_free=float(fixed(1)[0]-score),foreground_and_cal=params.tolist(),
                        interpolation_chi2=float(np.linalg.norm(solve_triangular(chol,chk,lower=True))**2)))
    save_json("pr4_check.json",out)


if __name__=="__main__":
    import sys
    if "--release" in sys.argv: release()
    else: measure("--available" in sys.argv)

