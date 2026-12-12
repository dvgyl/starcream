"""Measure the published satellite panel at the marker and the historical aperture."""
from common import *
from PIL import Image
from scipy.spatial import cKDTree

def main():
    path=CAL/"he_figure1.png"
    assert sha(path)==reg["sha256"]
    fig=np.asarray(Image.open(path).convert("RGB"))
    assert fig.shape==(3150,3370,3)
    ybar=np.arange(1074,3111);colors=fig[ybar,3230]
    unique,inv=np.unique(colors,axis=0,return_inverse=True)
    levels=(3113.-ybar)/3402.
    lo=np.array([levels[inv==i].min() for i in range(len(unique))])
    hi=np.array([levels[inv==i].max() for i in range(len(unique))]);lo[np.argmin(lo)]=0.
    y,x=np.mgrid[2300:3105,1120:2040]
    _,lookup=cKDTree(unique.astype(float)).query(fig[y,x])
    fx=(x+.5)*820/3370-.5-271;fy=(y+.5)*766/3150-.5-509
    best=reg["fits"]["F814W"][0];phi,cx,cy,scale=best["fit"]
    dx,dy=(fx-124)/50.6,(fy-124)/50.6
    xx=cx+scale*(np.cos(phi)*dx-best["parity"]*np.sin(phi)*dy)
    yy=cy+scale*(np.sin(phi)*dx+best["parity"]*np.cos(phi)*dy)
    unit=phot["bands"]["F814W"]["header"]["uJy_per_rate"]/((50.6*3370/820)*.05*(50.6*3150/766)*.05)
    results={}
    for name,center in (("marker",TARGET),("He_peak",HE),("old",MID)):
        for mode in ("circle","pixel_centres"):
            u,v=(xx,yy) if mode=="circle" else (np.rint(xx),np.rint(yy))
            ap=np.hypot(u-center[0],v-center[1])<=8.5
            assert not any(part.any() for part in (ap[0],ap[-1],ap[:,0],ap[:,-1]))
            results[name+"_"+mode]=[float(c[lookup][ap].sum()*unit) for c in (lo,hi)]
    dump("published_comparison.json",dict(url=reg["source"],sha256=sha(path),figure_size=[3370,3150],
                                     F814W_uJy=results,original_pixel_arcsec=.05))
    print(results)
if __name__=="__main__":main()

