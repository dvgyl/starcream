"""Build positive PSF kernels from flight encircled-energy curves."""
from common import *
import csv
from scipy.optimize import nnls
from scipy.signal import fftconvolve

def calibration_rows(b):
    if b in BANDS[:2]:
        with (CAL/"uvis_ee.csv").open() as stream:
            rec = next(row for row in csv.DictReader(stream) if row["FILTER"]==b)
        return np.array([(float(k[5:]),float(v)) for k,v in rec.items() if k.startswith("APER#")]).T
    if b=="F814W":
        rows = (CAL/"acs_ee.txt").read_text().splitlines()
        radii = next(v for v in rows if v.startswith("-999")).split()[1:]
        frac = next(v for v in rows if v.startswith(b)).split()[1:]
        return np.array(radii,float)*.05, np.array(frac,float)
    a,b = (CAL/"ir_ee.txt").read_text().splitlines()
    return np.array([float(v.rstrip("″")) for v in a.split()[3:]]), np.array(b.split()[2:],float)

def psf_spec(b, meta):
    r,e = calibration_rows(b)
    wave = meta[b]["pivot_angstrom"]*1e-10
    diffraction = 1.028*wave/2.4*206264.806
    native = {"F336W":.0396,"F438W":.0396,"F814W":.05,"F160W":.128}[b]
    core = np.sqrt((diffraction/2.355)**2 + native**2/12 + .014**2)
    sigmas = np.array([core, 1.50*core, .090, .19, .39, .80, 1.65, 3.2])
    basis = 1-np.exp(-.5*(r[:,None]/sigmas)**2)
    amps = nnls(np.vstack([basis, np.ones(8)*30]),np.r_[e,30.])[0]
    amps /= amps.sum()
    return sigmas, amps, dict(diffraction_fwhm_arcsec=diffraction, native_pixel_arcsec=native,
        reference_r_arcsec=r, reference_EE=e, sigma_arcsec=sigmas, weights=amps,
        max_reference_EE_deviation=float(np.max(abs(basis@amps-e))))

def sampled(sigmas, amps, mode, xy=(0.,0.)):
    # A common circular truncation sets the finite image operator. Vary its radius in the stress tests.
    cutoff = {"narrow":1.6, "nominal":2., "broad":2.4}[mode]
    n = int(np.ceil(cutoff/PIX))+1
    yy,xx = np.mgrid[-n:n+1,-n:n+1]
    dx,dy=(xx-xy[0])*PIX,(yy-xy[1])*PIX
    rad2=dx*dx+dy*dy
    s=np.asarray(sigmas)*{"narrow":.85,"nominal":1.,"broad":1.15}[mode]
    a=amps.copy()
    wing = s>=.13
    a[wing] *= {"narrow":.75,"nominal":1.,"broad":1.25}[mode]
    a/=a.sum()
    out = sum(z*np.exp(-.5*rad2/w**2)/(2*np.pi*w*w)*PIX**2 for z,w in zip(a,s))
    out[rad2>cutoff**2]=0
    fraction = float(np.sum(a*(1-np.exp(-.5*(cutoff/s)**2))))
    return out/out.sum(),fraction

class Optics:
    def __init__(self, meta, modes=("nominal",)*4, offsets=OFF):
        self.offsets=np.asarray(offsets)
        self.native,self.effective,self.description=[],[],[]
        for k,band in enumerate(BANDS):
            s,a,desc=psf_spec(band,meta)
            mode=modes[k]
            p,frac=sampled(s,a,mode)
            phase=self.offsets[k]-np.rint(self.offsets[k])
            q,_=sampled(s,a,mode,phase)
            eff=move(q,-phase)
            eff/=eff.sum()
            self.native.append(p)
            self.effective.append(eff)
            desc.update(finite_energy_fraction=frac,mode=mode)
            self.description.append(desc)
        self.match=[self.combine([p for k,p in enumerate(self.effective) if k!=i]) for i in range(4)]
        self.common=self.combine(self.effective)
    @staticmethod
    def combine(kernels):
        out=kernels[0]
        for k in kernels[1:]:
            out=fftconvolve(out,k,mode="full")
        out=np.maximum(out,0)
        return out/out.sum()
    def aligned(self, images):
        return [move(i,-off) for i,off in zip(images,self.offsets)]
    def matched(self,images):
        return np.array([blur(im,p) for im,p in zip(self.aligned(images),self.match)])
    def weights(self, mask, band):
        # The transpose of linear resampling and convolution maps an aperture to native pixels.
        return move(blur(mask,self.match[band][::-1,::-1]),self.offsets[band])

def ee(kernel, r):
    cy,cx = (np.array(kernel.shape)-1)/2
    return float((circle([cx,cy],r,sub=8,shape=kernel.shape)*kernel).sum())

def radial_fwhm(kernel):
    cy,cx = np.array(kernel.shape)//2
    line = kernel[cy,cx:]
    radii = np.arange(len(line))*PIX
    k=np.where(line<=line[0]*.5)[0][0]
    return 2*float(np.interp(line[0]*.5, line[k-1:k+1][::-1], radii[k-1:k+1][::-1]))

def satellite(pos, psf, offset, re=.21, n=1., q=.85, angle=30.):
    # Subpixel integration of a Sersic profile on the native band grid.
    from scipy.special import gammaincinv
    bn=gammaincinv(2*n,.5)
    im=np.zeros_like(X,dtype=float)
    th=np.radians(angle)
    for u in (-.375,-.125,.125,.375):
        for v in (-.375,-.125,.125,.375):
            dx,dy=(X+u-pos[0]-offset[0])*PIX,(Y+v-pos[1]-offset[1])*PIX
            r=np.hypot(dx*np.cos(th)+dy*np.sin(th),(-dx*np.sin(th)+dy*np.cos(th))/q)
            im+=np.exp(-bn*(r/re)**(1/n))
    im/=im.sum()
    return blur(im,psf)

