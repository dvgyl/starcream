"""Convert to matched rest bands and test empirical colour templates."""
import hashlib
import io
import json

import numpy as np
import requests
from astropy.io import fits
from astropy.table import Table
from scipy.optimize import nnls
from design import OUT,HB

REF=OUT/"calibration"
SUN="https://archive.stsci.edu/hlsps/reference-atlases/cdbs/calspec/sun_reference_stis_002.fits"
FPS="https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID="
FILTERS=dict(zip([*HB,"V"],["HST/WFC3_UVIS2.F336W","HST/WFC3_UVIS2.F438W","HST/ACS_WFC.F814W","HST/WFC3_IR.F160W","Generic/Bessell.V"]))

def sample(name,url,inventory):
    p=REF/name
    if not p.exists():
        r=requests.get(url,timeout=40);r.raise_for_status();p.write_bytes(r.content)
    data=p.read_bytes();inventory[name]=dict(url=url,sha256=hashlib.sha256(data).hexdigest())
    return io.BytesIO(data)

def main():
    REF.mkdir(exist_ok=True);inventory={}
    with fits.open(sample("sun.fits",SUN,inventory)) as h:
        wave=np.array(h[1].data["WAVELENGTH"],float)
        fnu=np.array(h[1].data["FLUX"],float)*wave**2/2.99792458e18*1e29
    z=.222; distance=1136.8*3.085677581491367e22
    attenuation=(149597870700./distance)**2*(1+z)
    bands={}
    for b,f in FILTERS.items():
        curve=Table.read(sample(b+".xml",FPS+f,inventory),format="votable")
        wl=np.array(curve["Wavelength"],float)/(1+z if b!="V" else 1.)
        tr=np.array(curve["Transmission"],float)
        grid=np.unique(np.r_[wl,wave[(wave>wl[0])&(wave<wl[-1])]])
        wt=np.interp(grid,wl,tr)/grid
        integrate=lambda val:float(np.trapezoid(wt*val,grid)/np.trapezoid(wt,grid))
        bands[b]=dict(solar_uJy_at_distance=attenuation*integrate(np.interp(grid,wave,fnu)),
                      mean_shape_red=integrate((grid/5500.)**1.5))
    ha=json.loads((OUT/"hst.json").read_text())
    fits_out={};colours={}
    for host in ("circular","elliptical","m34","m134"):
        inner=np.array([ha["rings"][b][host]["inner"]["total_uJy"] for b in HB])
        outer=np.array([ha["rings"][b][host]["outer"]["total_uJy"] for b in HB])
        target=np.array([ha["bands"][b]["aperture"]["hosts"][host]["residual_rate"]*ha["bands"][b]["header"]["uJy_per_rate"] for b in HB])
        # Positive empirical spectra form an exploratory model. The final bounds allow independent colours.
        bank=[]
        for rk in ("inner","outer"):
            t=np.array([ha["rings"][b][host][rk]["sector_mean_uJy"] for b in HB]).T
            for k,spec in enumerate(t):
                if k in (11,0,1,2): continue
                if np.all(spec>0): bank.append(spec/spec[2])
        bank=np.array(bank).T; red=np.array([bands[b]["mean_shape_red"] for b in HB]);red/=red[2]
        amplitudes,_=nnls(bank,target)
        full=np.column_stack((bank,red));with_sat,_=nnls(full,target)
        fits_out[host]=dict(target_uJy=target.tolist(),templates=len(bank.T),arc_residual_l2_uJy=float(np.linalg.norm(bank@amplitudes-target)),
                            arc_red_residual_l2_uJy=float(np.linalg.norm(full@with_sat-target)),f814_red_amplitude_uJy=float(with_sat[-1]))
        def colors(vec):
            return [float(-2.5*np.log10(a/b)) if min(a,b)>0 else None for a,b in zip(vec[:-1],vec[1:])]
        colours[host]=dict(inner=colors(inner),outer=colors(outer),inner_uJy=inner.tolist(),outer_uJy=outer.tolist())
    total_blue=bands["V"]["solar_uJy_at_distance"]*2.5e8
    for b in HB:
        bands[b]["example_flat_total_uJy"]=total_blue
        bands[b]["example_red_total_uJy"]=total_blue*bands[b]["mean_shape_red"]/bands["V"]["mean_shape_red"]
        v=ha["bands"][b];a=v["aperture"];cal=v["header"]["uJy_per_rate"]/1e6
        bands[b]["Lsun_bounds"]={k:a[k]*cal/bands[b]["solar_uJy_at_distance"] for k in ("free_upper_micro","host_upper_micro")}
    (OUT/"colours.json").write_text(json.dumps(dict(rest_bands=bands,ring_colours=colours,empirical_unmixing=fits_out,inputs=inventory),indent=2)+"\n")
    print({b:round(bands[b]["example_red_total_uJy"],4) for b in HB})
if __name__=="__main__":
    main()
