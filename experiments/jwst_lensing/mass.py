"""Search the F277W consistency slice. Admission uses a separate scalar implementation."""
import math
import re
from functools import cached_property

import numpy as np
from scipy import sparse
from scipy.optimize import least_squares, linprog, root
from scipy.signal import fftconvolve
from scipy.stats import norm
from discovery import ROOT, DATA, QUAD, image, sky_stamps, positions, save, digest

FOLDER = DATA/QUAD
SCALE = 0.06
STEP = 1.2/23
SIG = np.geomspace(.02, 6, 13)
# Raw FITS row increases towards positive sky y. The light basis is fixed on this grid.
LIGHT = (-.00760, -.01460, .46839, -1.46573)
UNIT = 10**9


def catalogue():
    ref = (FOLDER/"F115W/result/sie_model.results").read_text().split("Maximum Log Likelihood Model:")[1].split("Summary")[0]
    red = (FOLDER/"F277W/result/sie_model.results").read_text().split("instances")[-1]
    def take(src, key):
        return float(re.search(r"^\s*"+key+r"\s+([-\d.]+)", src, re.M)[1])
    return [take(ref,k) for k in ("centre_0","centre_1","ell_comps_0","ell_comps_1")]+[take(red,k) for k in ("einstein_radius","gamma_1","gamma_2","grid_offset_0","grid_offset_1")]

CY,CX,E0,E1,B0,G0,G2,OY,OX=catalogue()


def affine(y,x):
    dy,dx=y-CY,x-CX
    e=np.hypot(E0,E1)
    q=(1-e)/(1+e)
    angle=np.arctan2(E0,E1)/2
    co,si=np.cos(angle),np.sin(angle)
    xp,yp=co*dx+si*dy,-si*dx+co*dy
    f=np.sqrt(1-q*q)
    psi=np.sqrt(q*q*xp*xp+yp*yp+1e-8)
    k=2*q/((1+q)*f)
    ax=k*np.arctan(f*xp/psi)
    ay=k*np.arctanh(f*yp/psi)
    return ((y-G2*dx, co*ay+si*ax,-dy),(x-G2*dy,co*ax-si*ay,dx))


def map_xy(y,x,b,g):
    return np.array([c-b*a-g*t for c,a,t in affine(y,x)])


def hats(axes, bbox):
    # Four corners give both coordinate extrema for each affine ray.
    ylo,yhi,xlo,xhi=bbox
    axes_bounds=[]
    for c,a,t in axes:
        vv=np.array([c-b*a-g*t for b in (ylo,yhi) for g in (xlo,xhi)])
        axes_bounds.append(((vv.min(0)+.6)/STEP,(vv.max(0)+.6)/STEP))
    return axes_bounds


def sparse_hats(bounds, upper):
    (yl,yu),(xl,xu)=bounds
    n=len(yl)
    ys=np.floor(yl).astype(int)
    xs=np.floor(xl).astype(int)
    def factor(i,l,u):
        if upper:
            return np.maximum(0,1-np.maximum(np.maximum(l-i,i-u),0))
        return np.maximum(0,1-np.maximum(abs(l-i),abs(u-i)))
    rows=[]; cols=[]; vals=[]
    for iy in range(int(np.ceil((yu-yl).max()))+2):
        j=ys+iy
        hy=factor(j,yl,yu)
        for ix in range(int(np.ceil((xu-xl).max()))+2):
            k=xs+ix
            weight=hy*factor(k,xl,xu)
            live=(j>=0)&(j<24)&(k>=0)&(k<24)&(weight>0)
            rows.append(np.flatnonzero(live)); cols.append((24*j[live]+k[live])); vals.append(weight[live])
    return sparse.coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(n,576)).tocsr()


class Setup:
    def __init__(self):
        d,n,valid,p,s=image(FOLDER,"F277W")
        self.raw=d; self.psf=p
        mid=len(d)//2
        # Sparse annulus and exterior control ring. Selection uses geometry and masks only.
        offsets=[(i,j) for i in range(-14,15,2) for j in range(-14,15,2)
                 if 3**2<=i*i+j*j<=14**2 and valid[mid+i,mid+j]]
        self.offset=np.array(offsets)
        iy,ix=self.offset.T
        self.data=d[mid+iy,mid+ix]
        self.noise=n[mid+iy,mid+ix]
        self.stamps=sky_stamps(d,valid,s)
        sigma=float(self.stamps.std(axis=0,ddof=1).max())
        self.pixsigma=np.sqrt(sigma**2 + self.noise**2)
        # Opposite and nearby pairs give fixed, zero-sum contrast measurements.
        index={tuple(z):i for i,z in enumerate(offsets)}
        pairs=[((i,j),(i,j+2)) for i,j in [(-6,-2),(-6,0),(-2,-6),(0,-6),(2,4),(0,6),(6,-2),(6,0)]]
        self.W=np.zeros((len(pairs),len(offsets)))
        for row,(ij,kl) in zip(self.W,pairs):
            row[index[ij]]=1; row[index[kl]]=-1
        pair_sd=float(np.std(self.stamps[:,2,1]-self.stamps[:,2,3],ddof=1))
        self.sigmas=np.r_[self.pixsigma,np.sqrt(pair_sd**2+(self.W**2)@(self.noise**2))]
        self.radii=self.sigmas*np.r_[np.full(len(iy),norm.isf(.002/(2*len(iy)))),np.full(len(pairs),norm.isf(.008/(2*len(pairs))))]
        self.obs=self.augment(self.data)
        self.r=int(np.max(abs(self.offset)))+len(p)//2
        coords=np.arange(-self.r,self.r+1)
        y,x=np.meshgrid(coords,coords,indexing="ij")
        self.y=y.ravel(); self.x=x.ravel()
        self.axes=[]
        for dy in (-.25,.25):
            for dx in (-.25,.25):
                self.axes.append(affine((self.y+dy)*s-OY,(self.x+dx)*s-OX))
        self.P=np.zeros((len(iy),len(self.y)))
        for k,(i,j) in enumerate(offsets):
            ky,kx=i-self.y+len(p)//2,j-self.x+len(p)//2
            mask=(ky>=0)&(ky<len(p))&(kx>=0)&(kx<len(p))
            self.P[k,mask]=p[ky[mask],kx[mask]]
        self.light=self.light_columns(LIGHT)
        self.M=self.augment(self.light)

    def light_input(self,pars):
        cy,cx,q,pa=pars
        total=np.zeros((len(self.y),len(SIG)))
        for dy in range(-2,3):
            for dx in range(-2,3):
                y=(self.y+dy/5)*SCALE-cy; x=(self.x+dx/5)*SCALE-cx
                u=x*np.cos(pa)+y*np.sin(pa)
                v=y*np.cos(pa)-x*np.sin(pa)
                total+=np.exp(-.5*(u*u+(v/q)**2)[:,None]/SIG**2)
        return total/25

    def light_columns(self,pars):
        return self.P@self.light_input(pars)

    def augment(self,a):
        return np.concatenate((a,self.W@a))

    def pair(self,b,g):
        grid=sum(sparse_hats(hats(ax,(b,b,g,g)),True) for ax in self.axes)*.25
        F=(grid.T@self.P.T).T
        return np.column_stack((self.augment(F),self.M,self.augment(np.ones(len(self.P)))))

    def bounds(self,box):
        lo=sum(sparse_hats(hats(ax,box),False) for ax in self.axes)*.25
        hi=sum(sparse_hats(hats(ax,box),True) for ax in self.axes)*.25
        P=self.augment(self.P)
        pos=P.clip(min=0); neg=P.clip(max=0)
        ub=(hi.T@pos.T+lo.T@neg.T).T
        lb=(lo.T@pos.T+hi.T@neg.T).T
        return lb,ub

    def point(self,b,g):
        K=self.pair(b,g)
        m,n=K.shape
        A=np.c_[np.r_[K,-K],-np.tile(self.radii,2)]
        obj=np.r_[np.zeros(n),1.]
        fit=linprog(obj,A_ub=A,b_ub=np.r_[self.obs,-self.obs],bounds=[(0,None)]*(n-1)+[(None,None),(0,None)],method="highs")
        return fit

    def dual(self,box,delta):
        lb,ub=self.bounds(box)
        # One nonnegative coefficient for each sign of each measurement.
        cone=np.c_[np.column_stack((ub,self.M)).T,-np.column_stack((lb,self.M)).T]
        scale=np.abs(cone).max(axis=1)
        live=scale>0
        cone=cone[live]/scale[live,None]
        sky=self.augment(np.ones(len(self.P)))
        h=self.radii+delta
        obj=np.r_[h-self.obs,h+self.obs]
        n=len(sky)
        res=linprog(obj,A_ub=np.r_[cone,np.ones((1,2*n))],b_ub=np.r_[np.full(len(cone),-1e-7),1.],
                    A_eq=[np.r_[sky,-sky]],b_eq=[0],method="highs")
        if not res.success: return None
        return -res.fun,res.x[:n]-res.x[n:]
