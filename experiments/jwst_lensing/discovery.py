"""Read only COWLS discovery images and measure the sky in their native units."""
import hashlib
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
from scipy.stats import norm

ROOT = Path(__file__).resolve().parent
DATA = ROOT.parents[1] / "datasets" / "cowls" / "M25"
QUAD = "COSJ100018+022138"
BANDS = ("F150W", "F277W")


def save(name, data):
    (ROOT / name).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def positions(folder):
    obj = json.loads((folder / "positions.json").read_text())
    return np.array(obj["arguments"]["values"]["array"] if isinstance(obj, dict) else obj)


def image(folder, band):
    if folder.parent != DATA or band not in BANDS:
        raise ValueError("Expected an M25 discovery image")
    names = ("data", "noise_map", "mask_extra_galaxies", "psf_71x71")
    d, n, m, p = [np.asarray(fits.getdata(folder / band / (name + ".fits")), float) for name in names]
    p = p.reshape((int(np.sqrt(p.size)),) * 2)
    scale = fits.getheader(folder / band / "psf.fits")["PIXSCALE"]
    valid = (m == 0) & np.isfinite(d) & np.isfinite(n) & (n > 0) & (d != -99)
    return d, n, valid, p / p.sum(), scale


def sky_stamps(d, valid, scale):
    # Keep entire 5 by 5 stamps outside the catalogue lens and inside the mask.
    # Reject bright fields on a disjoint guard ring. Keep both tails of the core.
    m = d.shape[0] // 2
    yy, xx = np.indices(d.shape)
    outer = valid & (((yy-m)**2 + (xx-m)**2) * scale**2 > 3.5**2)
    center = np.median(d[outer])
    s = 1.4826 * np.median(np.abs(d[outer] - center))
    stamps = []
    for y in range(4, len(d)-4, 6):
        for x in range(4, d.shape[1]-4, 6):
            sl = np.s_[y-3:y+4, x-3:x+4]
            if not outer[sl].all():
                continue
            block = d[sl]
            ring = np.r_[block[0], block[-1], block[1:-1,0], block[1:-1,-1]]
            if abs(np.mean(ring)-center) <= 2*s:
                stamps.append(block[1:-1,1:-1])
    stamps = np.array(stamps)
    if len(stamps) < 200:
        raise ValueError(f"Only {len(stamps)} blank stamps")
    return stamps


def calibration(stamps):
    means = stamps.mean(axis=(1,2))
    center = float(np.median(means))
    # Entire stamp-to-stamp scatter, with a three-sigma envelope for sky drift.
    return center, float(3 * np.std(means, ddof=1)), np.cov(stamps.reshape(-1,25).T)


def screen():
    rows = []
    for path in sorted(DATA.iterdir()):
        result = json.loads((path/"result.json").read_text())
        snr = [result.get(b+"_max_lensed_source_signal_to_noise_ratio") for b in BANDS]
        rows.append(dict(lens=path.name, snr=snr, selected=all(x is not None and x>=10 for x in snr)))
    return rows
