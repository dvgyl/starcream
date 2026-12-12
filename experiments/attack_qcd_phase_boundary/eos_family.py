"""Low-density inputs, explicit high-density bridges, and floating-point stars."""
from ctypes import CDLL, POINTER, c_double, c_int
from fractions import Fraction as F
from functools import lru_cache
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from starcream.qcd.eos import E0, HIGH, K, MU_H, N_L, SOLAR_KM, knots

HERE = Path(__file__).resolve().parent
LENGTH = 1 / math.sqrt(4*math.pi*E0*float(K))
SOLAR = float(SOLAR_KM)
from inputs_eos import N0, rows_to_points

@lru_cache(None)
def low_input(branch, nt, crust="linear"):
    points,n=rows_to_points(branch,nt,crust)
    arr=np.array(points,dtype=float)
    slopes=np.diff(arr[:,1])/np.diff(arr[:,0])
    if np.any(slopes<=0): raise ValueError("Nonmonotone EOS")
    low=np.column_stack((arr[:-1,0],arr[1:,0],arr[:-1,1],slopes))
    return low,arr[-1,0],arr[-1,1],float(n),max(1/slopes)

def add(rowlist, p, e, mu, q, s):
    if q<p: raise ValueError("Layer pressure decreases.")
    if q==p: return e,mu
    b=1/s
    rowlist.append((p,q,e,b))
    w=e+p
    return e+b*(q-p), mu*math.exp(math.log1p((b+1)*(q-p)/w)/(b+1))

def explicit_eos(branch,nt,X,s,jump=0.,delay=0.,second=0.,trace=False,crust="linear",turn=300.):
    """Build a fixed EOS. A conformal tail reaches the chosen pQCD endpoint."""
    low,p,e,n,peak=low_input(branch,nt,crust)
    if peak>s+1e-13: return None
    if trace and np.any(low[:,2]<3*low[:,0]): return None
    rows=[]
    mu=(p+e)/n
    e+=jump
    if second:
        q=p+delay
        e,mu=add(rows,p,e,mu,q,s)
        p=q
        if trace and e<3*p: return None
        e+=second
    if s>1/3+1e-12:
        q=max(turn,p)
        if trace:
            q=min(q,p+(e-3*p)/(3-1/s))
        if q<p-1e-10: return None
        q=max(q,p)
        e,mu=add(rows,p,e,mu,q,s)
        p=q
    elif s<1/3-1e-12:
        # The two high-density pieces must also obey a sub-conformal cap.
        pass
    tail=min(s,1/3)
    k=1/tail
    nh,ph=map(float,HIGH[X])
    if mu>=MU_H or p>=ph: return None
    # w = eps+P. Along each tail branch w is proportional to mu^(1+1/s).
    u=(mu/MU_H)**(k+1)
    a=(p+e)/u
    b=MU_H*nh
    if b<=a: return None
    v=(b-(e+p)-(k+1)*(ph-p))/(b-a)
    if not u<=v<=1: return None
    ps=p+a*(v-u)/(k+1)
    eh=b*v-ps
    before=e+k*(ps-p)
    if eh<before-1e-9 or (trace and min(e-3*p,b-4*ph)<-1e-8): return None
    add(rows,p,e,mu,ps,tail)
    rows.append((ps,1e7,eh,k))
    return EOS(np.vstack((low,np.asarray(rows))),ps)

@lru_cache(None)
def lib():
    path=HERE/("tov_scan.dylib" if sys.platform=="darwin" else "tov_scan.so")
    source=HERE/"tov_scan.c"
    if not path.is_file() or path.stat().st_mtime<source.stat().st_mtime:
        subprocess.run(["cc","-O3","-std=c99","-shared","-fPIC",str(source),"-o",str(path),"-lm"],check=True,cwd=HERE)
    fn=CDLL(str(path)).surface
    fn.argtypes=[POINTER(c_double),c_int,c_double,c_double,c_double,POINTER(c_double)]
    fn.restype=c_int
    return fn

class EOS:
    def __init__(self,rows,bridge):
        self.rows=np.asarray(rows)
        self.bridge=bridge
        normalized=self.rows.copy()
        normalized[:,:3]/=E0
        self.buffer=np.ascontiguousarray(normalized)
        self.ptr=self.buffer.ctypes.data_as(POINTER(c_double))

    def star(self,pc,accuracy=1.):
        out=(c_double*3)()
        code=lib()(self.ptr,len(self.buffer),pc/E0,.003/accuracy,.16/accuracy,out)
        if code: raise ArithmeticError(f"Integration failed at {pc:g}, code {code}.")
        x,c,y=out
        r=LENGTH*math.sqrt(x)
        d=1-2*c
        h=2-y+2*c*(y-1)
        den=2*c*(6-3*y+3*c*(5*y-8))+4*c**3*(13-11*y+c*(3*y-2)+2*c*c*(1+y))+3*d*d*h*math.log1p(-2*c)
        lam=16*d*d*h/(15*den)
        return c*r/SOLAR,r,lam

    def first_peak(self,acc=1.):
        # Survey the first neutron-star branch. Explicitly sample each jump.
        jumps=[self.rows[i,0] for i in range(1,len(self.rows))
               if self.rows[i,2]-self.rows[i-1,2]-self.rows[i-1,3]*(self.rows[i-1,1]-self.rows[i-1,0])>1e-5]
        grid=sorted(set(np.geomspace(12,4000,19))|{float(p) for p in jumps if 12<p<4000})
        vals=[self.star(p,acc)[0] for p in grid]
        for i in range(1,len(grid)-1):
            if vals[i]>=max(vals[i-1],vals[i+1]):
                opt=minimize_scalar(lambda p:-self.star(p,acc)[0],bounds=(grid[i-1],grid[i+1]),
                                    method="bounded",options={"xatol":2e-5})
                peaks=[(grid[i],vals[i]),(float(opt.x),-float(opt.fun))]
                return max(peaks,key=lambda v:v[1])
        return None

    def at_mass(self,m,peak,acc=1.):
        lo=8.
        if self.star(lo,acc)[0]>=m or self.star(peak,acc)[0]<m: return None
        p=brentq(lambda p:self.star(p,acc)[0]-m,lo,peak,xtol=6e-11)
        return (p,*self.star(p,acc))
