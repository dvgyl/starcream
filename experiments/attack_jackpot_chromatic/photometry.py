"""Fit the foreground, learn counter-arc colours and measure aperture statistics."""
from common import *
from optics import Optics, satellite
from scipy.linalg import solve_triangular
from scipy.optimize import nnls

TRAIN = np.vstack([polar(r,np.arange(0,360,12.)) for r in (1.00,1.22,1.44,1.62)])
BLANK = np.vstack([polar(2.55,np.arange(0,360,30.)),polar(.71,np.arange(15,360,30.))])
ALL_POS = np.vstack([POSITIONS,TRAIN,BLANK])
N_POS,N_TRAIN = len(POSITIONS),len(TRAIN)
TRAIN_SL = slice(N_POS,N_POS+N_TRAIN)
BLANK_SL = slice(N_POS+N_TRAIN,None)
def aperture_bank():
    return np.stack([circle(p,.34 if i<N_POS or i>=N_POS+N_TRAIN else .24,sub=6).ravel()
                     for i,p in enumerate(ALL_POS)])

class Host:
    def __init__(self, band, image, variant):
        cx,cy=CENTER+OFF[band]
        dx,dy=(X-cx)*PIX,(Y-cy)*PIX
        rad=np.hypot(dx,dy)
        theta=np.arctan2(dy,dx)
        basis=[np.ones_like(rad)]
        ellipses=[(.77,-27.),(.94,28.)] if variant!="round" else [(1.,0.)]
        for q,phi in ellipses:
            a=np.deg2rad(phi)
            r2=(dx*np.cos(a)+dy*np.sin(a))**2+((-dx*np.sin(a)+dy*np.cos(a))/q)**2
            for s in (.072,.15,.31,.62,1.14,2.10,3.6):
                g=np.exp(-.5*r2/s**2)
                basis.append(g)
                if variant=="harmonic" and q==.77 and .60<s<2.2:
                    for m in (1,3,4):
                        for phase in (0.,np.pi/2,np.pi,3*np.pi/2):
                            basis.append(g*(1+.30*np.cos(m*theta-phase)))
        self.design=np.stack(basis,axis=-1).reshape(image.size,-1)
        # Both rings and the marker neighbourhood are omitted from the foreground training.
        self.train=(((rad<.91)|((rad>1.78)&(rad<1.86))|(rad>2.45)) & (rad<3.1)
                    & (np.hypot(X-OFF[band,0]-TARGET[0],Y-OFF[band,1]-TARGET[1])*PIX>.55)
                    & ((X+2*Y)%3==0)).ravel()
        a=self.design[self.train]; y=image.ravel()[self.train]
        wt=np.ones(len(y))
        for _ in range(4):
            aw=a*wt[:,None]
            # A small ridge stabilizes nearly identical positive angular components.
            col=np.linalg.norm(aw,axis=0)
            z=aw/col
            chol=np.linalg.cholesky(z.T@z + np.eye(z.shape[1])*1.e-7)
            self.tri=chol.T
            self.map=solve_triangular(chol,z.T*wt[None,:],lower=True)
            self.norm=col
            coeff=self.fit(image)
            res=y-a@coeff
            floor=max(mad(res),1.e-10)
            wt=np.minimum(1.,np.sqrt(1.5*floor/np.maximum(abs(res),1.e-12)))
        self.coeff=coeff
    def fit(self,image):
        rhs=self.map@image.ravel()[self.train]
        return nnls(self.tri,rhs,maxiter=2000)[0]/self.norm
    def predict(self,coeff=None):
        return (self.design@(self.coeff if coeff is None else coeff)).reshape(X.shape)

class Measurement:
    def __init__(self,images,optics,masks,hosts):
        self.images,self.optics,self.hosts,self.masks=images,optics,hosts,masks
        aligned=optics.matched(images)
        self.sky=masks@aligned.reshape(4,-1).T
        self.foreground=[]
        self.projected=[]
        for k,h in enumerate(hosts):
            # Only these aperture moments of the foreground basis enter the estimator.
            moments=[]
            for raw in h.design.T:
                sky=blur(move(raw.reshape(X.shape),-optics.offsets[k]),optics.match[k])
                moments.append(masks@sky.ravel())
            self.projected.append(np.array(moments).T)
            self.foreground.append(self.projected[k]@h.coeff)
        self.net=self.sky-np.array(self.foreground).T

    def inject_table(self,position,sed,fluxes,shape=(.21,1.,.85),true_psfs=None,anchor=None):
        p=POSITIONS[position]
        psfs=self.optics.native if true_psfs is None else true_psfs
        profiles=[satellite(p,psf,off,*shape) for psf,off in zip(psfs,OFF)]
        norm=(profiles[2]*circle((p if anchor is None else anchor)+OFF[2],.34,sub=6)).sum()
        raw=np.array([im*s/norm for im,s in zip(profiles,sed)])
        matched=self.optics.matched(raw)
        addition=self.masks@matched.reshape(4,-1).T
        for f in fluxes:
            host=np.column_stack([w@h.fit(im+f*inj) for w,h,im,inj in
                                   zip(self.projected,self.hosts,self.images,raw)])
            yield f, self.sky+f*addition-host, f*addition[position], raw

def colours(net, position):
    # Blue light selects independent training apertures. No target red flux enters the colour fit.
    p=POSITIONS[position]
    a=net[TRAIN_SL]
    noise=np.maximum([mad(v) for v in net[BLANK_SL].T],.002)
    ok=(np.linalg.norm((TRAIN-TARGET)*PIX,axis=1)>.85)&(np.linalg.norm((TRAIN-p)*PIX,axis=1)>.85)
    ok &= (a[:,0]>max(.020,2.5*noise[0]*.24/.34))&(a[:,1]>max(.035,2.5*noise[1]*.24/.34))
    ok &= a[:,2]>0
    radii=np.linalg.norm((TRAIN-CENTER)*PIX,axis=1)
    th=np.arctan2(TRAIN[:,1]-CENTER[1],TRAIN[:,0]-CENTER[0])
    th0=np.arctan2(p[1]-CENTER[1],p[0]-CENTER[0])
    dist=np.abs(np.angle(np.exp(1j*(th-th0))))
    w=np.exp(-.5*((radii-np.linalg.norm((p-CENTER)*PIX))/.27)**2)/(1+.45*dist)
    if ok.sum()<5:
        raise ValueError(f"Too few bright counter-arc apertures: {ok.sum()}")
    ratios=[]
    for i,j in PAIRS:
        col=a[ok,i]/a[ok,j]
        order=np.argsort(col)
        cw=np.cumsum(w[ok][order]); med=col[order][np.searchsorted(cw,cw[-1]/2)]
        # Span the observed gradients. Add 0.10 dex on each side for unresolved structure.
        ratios.append([max(0.,np.min(col)/10**.10),max(0.,med),max(.01,np.max(col)*10**.10)])
    ratios=np.array(ratios)
    u,b,_,_=net[position]
    arc814=.5*(ratios[0,1]*b+ratios[1,1]*u)
    arc160=ratios[3,1]*b
    return ratios,net[position,2:]-[arc814,arc160],dict(n=int(ok.sum()),
        sample_rows=np.flatnonzero(ok),radius_range=radii[ok][[np.argmin(radii[ok]),np.argmax(radii[ok])]],
        radial_medians=[[np.median((a[ok,i]/a[ok,j])[radii[ok]<1.33]) if np.any(radii[ok]<1.33) else None,
                         np.median((a[ok,i]/a[ok,j])[radii[ok]>=1.33]) if np.any(radii[ok]>=1.33) else None]
                        for i,j in PAIRS])

def quick_net(images,optics,masks,hosts):
    maps=optics.matched([im-h.predict() for im,h in zip(images,hosts)])
    return masks@maps.reshape(4,-1).T

