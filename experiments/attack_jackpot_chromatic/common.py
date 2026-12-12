"""Read the calibrated Hubble cutouts and define the reference apertures."""
import hashlib
import json
import os
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["VECLIB_MAXIMUM_THREADS"] = "2"
OUT = Path(__file__).resolve().parent
PREV = OUT.parent / "attack_jackpot_4band"
DATA = OUT.parents[1] / "datasets/jackpot/multiband"
BANDS = ("F336W", "F438W", "F814W", "F160W")
CAL = OUT / "calibration"

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import astropy.units as u
from scipy.ndimage import shift
from scipy.signal import fftconvolve

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read_json(path):
    return json.loads(path.read_text())

def dump(name, value):
    def cast(x):
        if isinstance(x, np.ndarray):
            return x.tolist()
        if isinstance(x, np.generic):
            return x.item()
        raise TypeError(type(x))
    (OUT / name).write_text(json.dumps(value, indent=2, sort_keys=True, default=cast,
                                       allow_nan=False) + "\n")

reg = read_json(PREV / "registration.json")
phot = read_json(PREV / "hst.json")
CENTER = np.array(phot["centroid_red_xy"]["F814W"])
TARGET = np.array(reg["ballard"]["panels"]["F814W"]["solutions"][0]["target_xy"])
HE = np.array(reg["fits"]["F814W"][0]["target_xy"])
MID = np.array([53., 108.])
OFF = np.array([phot["shift_xy"][b] for b in BANDS])
PIX = 0.04
Y, X = np.indices((150, 150))
R = np.hypot(X-CENTER[0], Y-CENTER[1])*PIX
R_TARGET = np.linalg.norm(TARGET-CENTER)*PIX
PA = np.degrees(np.arctan2(CENTER[0]-TARGET[0], TARGET[1]-CENTER[1]))
def polar(radius, angle):
    a = np.radians(angle)
    return CENTER + np.stack([-np.sin(a), np.cos(a)], axis=-1)*np.asarray(radius)[...,None]/PIX

# Use the local sky WCS for the geodesic circle. The mosaic tangent point is far from the lens.
WCS814 = WCS(fits.getheader(next(DATA.glob("*f814w.fits")),"SCI"))
SKY_CENTER = WCS814.pixel_to_world(*CENTER)
SKY_MARKER = WCS814.pixel_to_world(*TARGET)
SEP_SKY = SKY_CENTER.separation(SKY_MARKER).arcsec
PA_SKY = SKY_CENTER.position_angle(SKY_MARKER).deg
ANGLES = (PA_SKY + np.arange(9)*40) % 360
control_sky = SKY_CENTER.directional_offset_by(ANGLES[1:]*u.deg, SEP_SKY*u.arcsec)
POSITIONS = np.vstack([TARGET, np.column_stack(WCS814.world_to_pixel(control_sky)), HE, MID])
PAIRS = ((2,1), (2,0), (3,2), (3,1))
def circle(pos, radius=.34, sub=8, shape=(150,150)):
    y,x = np.indices(shape)
    ix,iy = pos
    out = np.zeros(shape)
    for s in (np.arange(sub)+.5)/sub-.5:
        for t in (np.arange(sub)+.5)/sub-.5:
            out += (x-ix+s)**2 + (y-iy+t)**2 <= (radius/PIX)**2
    return out / sub**2

def move(im, offset):
    return shift(im, np.asarray(offset)[::-1], order=1, mode="grid-constant", prefilter=False)

def blur(im, kernel):
    return fftconvolve(im, kernel, mode="same")

def read_images():
    images, meta = [], {}
    for b in BANDS:
        p = next(DATA.glob("*_"+b.lower()+".fits"))
        with fits.open(p) as h:
            a, w = h["SCI"].data, h["WHT"].data
            head = h["SCI"].header
            assert a.shape == w.shape == (150,150) and np.isfinite(a).all() and (w>0).all()
            factor = head["PHOTFLAM"] * head["PHOTPLAM"]**2 * 1e29 / 2.99792458e18
            assert sha(p) == phot["bands"][b]["header"]["sha256"]
            images.append(a.astype(float)*factor)
            meta[b] = dict(file=p.name, sha256=sha(p), uJy_per_electron_s=factor,
                           pivot_angstrom=head["PHOTPLAM"], exposure_s=h[0].header["EXPTIME"])
    return np.stack(images), meta

def mad(a):
    a = np.asarray(a)
    return 1.4826*np.median(np.abs(a-np.median(a)))

