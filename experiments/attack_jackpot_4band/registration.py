"""Register the published F814W model with the local science images."""
import hashlib
import io
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates, gaussian_filter
from scipy.optimize import minimize
from PIL import Image

OUT = Path(__file__).resolve().parent
HST = OUT.parent / "frontier_scout/jackpot_hst_cutouts"
URL = "https://arxiv.org/html/2506.07978v1/normalized_residuals.png"

def science(band):
    return fits.getdata(next(HST.glob("*_" + band.lower() + ".fits")), "SCI").astype(float)

def run():
    raw = urlopen(URL, timeout=30).read()
    fig = np.asarray(Image.open(io.BytesIO(raw)).convert("RGB").resize((820, 766)), dtype=float)
    # Use the blue-to-yellow part of the printed intensity scale.
    # The green channel increases across the faint arc and satellite.
    green = fig[509:758, 20:269, 1]
    sat = fig[509:758, 271:520, 1]
    sy, sx = np.indices(sat.shape)
    core = ((sx - 69)**2 + (sy - 150)**2 < 13**2)
    sw = np.maximum(0, sat - np.median(sat[170:200, 90:130])) * core
    sub = np.array([(sx * sw).sum(), (sy * sw).sum()]) / sw.sum()
    y, x = np.mgrid[0:249:2, 0:249:2]
    dx, dy = (x - 124.0) / 50.6, (y - 124.0) / 50.6
    ann = (dx**2 + dy**2 > 0.95**2) & (dx**2 + dy**2 < 1.82**2)
    dx, dy, ref = dx[ann], dy[ann], green[y[ann], x[ann]]
    ref = (ref - ref.mean()) / ref.std()
    results = {}
    for b in ["F336W", "F438W", "F814W", "F160W"]:
        im = science(b)
        filtered = gaussian_filter(im, 1.0) - gaussian_filter(im, 8.)
        def xy(p, sign, x, y):
            phi, cx, cy, scale = p
            return (cx + scale*(np.cos(phi)*x - sign*np.sin(phi)*y),
                    cy + scale*(np.sin(phi)*x + sign*np.cos(phi)*y))
        def loss(p, sign):
            tx, ty = xy(p, sign, dx, dy)
            vals = map_coordinates(filtered, [ty, tx], order=1, mode="nearest")
            return -np.mean((vals - vals.mean()) * ref) / vals.std()
        modes = []
        for sign in [-1, 1]:
            seeds = [[a, 67, 82, 25] for a in np.arange(-np.pi, np.pi, np.pi/12)]
            best = min(seeds, key=lambda p: loss(p, sign))
            fit = minimize(loss, best, args=(sign,), method="Powell",
                           bounds=[(best[0]-.45, best[0]+.45), (62,72), (77,87), (23.5,26.5)],
                           options={"xtol":1e-5})
            target = xy(fit.x, sign, *((sub - 124.)/50.6))
            modes.append(dict(correlation=float(-fit.fun), parity=sign, fit=fit.x.tolist(),
                              target_xy=list(target)))
        results[b] = sorted(modes, key=lambda z: -z["correlation"])
    out = dict(source=URL, sha256=hashlib.sha256(raw).hexdigest(), figure_size=[820,766],
               satellite_panel_xy=sub.tolist(), fits=results, ballard=observed_cross())
    (OUT / "registration.json").write_text(json.dumps(out, indent=2)+"\n")
    for b, v in results.items():
        print(b, [(round(m['correlation'],3), [round(float(t),2) for t in m['target_xy']],m['parity']) for m in v])


def observed_cross():
    url = "https://arxiv.org/html/2309.04535v2/substructure_on_data.png"
    raw = urlopen(url, timeout=30).read()
    im = np.asarray(Image.open(io.BytesIO(raw)).convert("RGB").resize((900,325)), float)
    rows = {}
    for band, start in [("F814W",6), ("F336W",307)]:
        panel=im[32:318,start:start+286]
        cross=(panel[:,:,1]>165)&(panel[:,:,2]>165)&(panel[:,:,0]<115)
        ys,xs=np.where(cross & (np.indices(cross.shape)[0] < 145))
        mark=np.array([np.median(xs),np.median(ys)])
        yy,xx=np.indices(cross.shape)
        x=(xx-143.)/36
        y=(yy-143.)/36
        region=(np.hypot(x,y)>.83)&(np.hypot(x,y)<2.36)&(np.hypot(xx-mark[0],yy-mark[1])>13)
        # Use a high-pass filter on each registered version of the same band.
        brightness=panel[:,:,0]*.5+panel[:,:,1]
        z=(gaussian_filter(brightness,1.)-gaussian_filter(brightness,6.))[region]
        z=(z-z.mean())/z.std()
        x,y=x[region],y[region]
        sci=science(band)
        detail=gaussian_filter(sci,.8)-gaussian_filter(sci,4.5)
        solutions=[]
        for sign in [-1,1]:
            def project(p,x,y):
                a,cx,cy,scale=p
                return cx+scale*(np.cos(a)*x-sign*np.sin(a)*y),cy+scale*(np.sin(a)*x+sign*np.cos(a)*y)
            def score(p):
                u,v=project(p,x,y)
                vals=map_coordinates(detail,[v,u],order=1)
                return -np.mean((vals-vals.mean())*z)/vals.std()
            seeds=[[a,67,82,25] for a in np.arange(-np.pi,np.pi,np.pi/20)]
            def optimize(best):
                return minimize(score,best,method="Powell",bounds=[(best[0]-.30,best[0]+.30),(58,78),(72,92),(23,27)])
            trials = [optimize(best) for best in sorted(seeds,key=score)[:4]+[[0.,67,82,25]]]
            fit = min(trials, key=lambda f:f.fun)
            target=project(fit.x,*((mark-143)/36))
            solutions.append(dict(parity=sign,correlation=-fit.fun,fit=fit.x.tolist(),target_xy=list(target)))
        rows[band]=dict(mark_panel_xy=mark.tolist(),solutions=sorted(solutions,key=lambda v:-v["correlation"]))
    return dict(source=url,sha256=hashlib.sha256(raw).hexdigest(),panels=rows)

if __name__ == "__main__":
    run()
