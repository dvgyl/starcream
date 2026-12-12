"""Census of public HST HAP cutouts of SDSS J0946+1006: pixel scale, depth, and arc/host signal per filter."""
import sys, glob, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u

C0 = SkyCoord(146.7361667*u.deg, 10.1146667*u.deg)
for f in sorted(glob.glob(sys.argv[1] + "/*.fits")):
    with fits.open(f) as h:
        hd = [x for x in h if x.data is not None and x.data.ndim == 2]
        sci = hd[0]; hdr = sci.header; ph = h[0].header
        w = WCS(hdr); im = sci.data.astype(float)
        scale = abs(w.proj_plane_pixel_scales()[0].to(u.arcsec).value)
        x0, y0 = w.world_to_pixel(C0)
        yy, xx = np.indices(im.shape); r = np.hypot(xx - x0, yy - y0) * scale
        bg = im[(r > 2.3) & (r < 2.9) & np.isfinite(im)]
        med, sig = np.median(bg), 1.4826*np.median(np.abs(bg - np.median(bg)))
        core = np.nansum(im[r < 0.5]) - med*(r < 0.5).sum()
        ring = im[(r > 1.1) & (r < 1.8) & np.isfinite(im)] - med
        npx = ring.size
        print(f"nan_frac(<3\")={np.isnan(im[r<3]).mean():.2f} {f.split('_')[-1] if 'coarse' not in f else 'f160w_coarse':14s} scale={scale:.3f}\" "
              f"exptime={ph.get('EXPTIME', hdr.get('EXPTIME'))} bunit={hdr.get('BUNIT')} "
              f"bg_sigma={sig:.3g} host(<0.5\")={core:.3g} ring(1.1-1.8\") sum={ring.sum():.3g} "
              f"ring_SN={ring.sum()/(sig*np.sqrt(npx)):.0f} ring/host={ring.sum()/core:.2f}")
