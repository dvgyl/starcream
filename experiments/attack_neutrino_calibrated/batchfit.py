"""Profile all mass intervals in each simulated sky using Gaussian sufficient statistics."""
import ctypes
import subprocess
from functools import lru_cache

import numpy as np
from scipy.optimize import lsq_linear

from observations import HERE, select
from physics import box
from response import BRANCHES, PRIORS, attach_prior, fixed

F64 = np.ctypeslib.ndpointer(dtype="float64", flags="C_CONTIGUOUS")


@lru_cache(maxsize=1)
def native():
    src = HERE/"boxfit.c"
    lib = HERE/".tmp"/"boxfit.so"
    lib.parent.mkdir(exist_ok=True)
    if not lib.exists() or lib.stat().st_mtime_ns < src.stat().st_mtime_ns:
        subprocess.run(["cc","-O3","-fPIC","-shared",str(src),"-o",str(lib)], check=True)
    func = ctypes.CDLL(str(lib)).solve_boxes
    func.restype = ctypes.c_int
    func.argtypes = [ctypes.c_int,ctypes.c_int] + [F64]*7
    return func


class Face:
    def __init__(self, mat, lower, upper):
        self.n = mat.shape[1]
        self.scale = np.linalg.norm(mat,axis=0)
        self.j = mat/self.scale
        self.lo = np.ascontiguousarray(lower*self.scale)
        self.hi = np.ascontiguousarray(upper*self.scale)
        n = self.n
        if not n:
            return
        g = self.gram = np.ascontiguousarray(self.j.T@self.j)
        self.inv = np.zeros((1<<n,n,n))
        for mask in range(1,1<<n):
            k = [i for i in range(n) if mask & (1<<i)]
            self.inv[mask][np.ix_(k,k)] = np.linalg.inv(g[np.ix_(k,k)])

    def fit(self, target):
        if not self.n:
            return np.zeros(len(target)), np.empty((len(target),0))
        h = np.ascontiguousarray(target@self.j)
        x = np.empty_like(h)
        val = np.empty(len(h))
        err = native()(len(h),self.n,self.gram,self.inv,h,self.lo,self.hi,x,val)
        if err:
            raise ArithmeticError(f"The active-set solver failed at row {err}.")
        return val, x/self.scale


class Experiment:
    def __init__(self, family, sn, lens, regime, chart, *, open_cpl_endpoints=False):
        self.x, jac, offsets = chart
        jac, offsets = attach_prior(select(jac.T,sn).T, {b: select(v,sn) for b,v in offsets.items()},
                                    self.x,regime)
        self.held = fixed(lens,regime)
        self.free = [i for i in range(len(self.x)) if i not in self.held]
        delta = np.zeros_like(self.x)
        for i,v in self.held.items():
            delta[i] = v-self.x[i]
        ref = offsets["zero"][0] + jac@delta
        raw = {b: v-offsets["zero"][0] for b,v in offsets.items()}
        cols = np.column_stack([jac[:,self.free], raw["NO"].T, raw["IO"].T])
        q,r = np.linalg.qr(cols,mode="reduced")
        self.basis=q
        self.reference=ref
        self.catalog=sn
        self.regime=regime
        self.obs = -ref@q
        self.constant = float(ref@ref-self.obs@self.obs)
        n = len(self.free)
        self.J = r[:,:n]
        k = raw["NO"].shape[0]
        self.loc = {"zero": np.zeros((1,r.shape[0])), "NO":r[:,n:n+k].T, "IO":r[:,n+k:].T}
        lo,hi = box(family,open_cpl_endpoints=open_cpl_endpoints)
        self.lo=(lo-self.x)[self.free]
        self.hi=(hi-self.x)[self.free]
        # Eliminate the six ordinary cosmological and calibration coordinates. Check
        # their finite bounds at every winning solution and restore them when active.
        self.un = [i for i,k in enumerate(self.free) if k in (0,1,2,3,4,6)]
        self.bn = [i for i in range(n) if i not in self.un]
        self.ju = self.J[:,self.un]
        self.pinv = np.linalg.pinv(self.ju)
        qu = np.linalg.qr(self.ju,mode="complete")[0][:,len(self.un):]
        self.perp = qu
        self.parts = {}
        for b,means in self.loc.items():
            parts = []
            for k in range(max(1,len(means)-1)):
                mat = self.J[:,self.bn]
                low, high = self.lo[self.bn], self.hi[self.bn]
                if b!="zero":
                    mat=np.column_stack([mat,means[k+1]-means[k]])
                    low,high=np.r_[low,0.],np.r_[high,np.inf if k==len(means)-2 else 1.]
                parts.append((means[k],mat,Face(qu.T@mat,low,high)))
            self.parts[b]=parts

    def physical_mean(self,residual,tau):
        v=select(residual,self.catalog)
        if self.regime in PRIORS:
            mu,sd=PRIORS[self.regime]
            v=np.r_[v,(tau-mu)/sd]
        return (v-self.reference)@self.basis

    def mean(self,b,row):
        k,t = row["segment"],row["t"]
        offset = self.loc[b][k].copy()
        if b!="zero":
            offset += t*(self.loc[b][k+1]-offset)
        return offset+self.J@(np.array(row["x"])-self.x)[self.free]

    def slow(self, b, ys):
        out = np.full(len(ys),np.inf)
        for k, (v,mat,_) in enumerate(self.parts[b]):
            j = self.J if b=="zero" else np.column_stack([self.J,mat[:,-1]])
            lo = self.lo if b=="zero" else np.r_[self.lo,0.]
            hi = self.hi if b=="zero" else np.r_[self.hi,np.inf if k==len(self.parts[b])-1 else 1.]
            for i,y in enumerate(ys):
                chi = 2*lsq_linear(j,y-v,bounds=(lo,hi),method="bvls",tol=2e-11).cost
                out[i] = min(out[i],chi)
        return out

    def fit(self,b,ys):
        yy=ys@self.perp
        best=np.full(len(ys),np.inf)
        uncon=np.zeros((len(ys),len(self.un)))
        for v,mat,face in self.parts[b]:
            rhs = yy-v@self.perp
            gain,z=face.fit(rhs)
            chi=np.einsum("ij,ij->i",rhs,rhs)+gain
            keep=chi<best
            if np.any(keep):
                best[keep]=chi[keep]
                uncon[keep]=(ys[keep]-v-z[keep]@mat.T)@self.pinv.T
        violated = np.any((uncon<self.lo[self.un]-1.e-8)|(uncon>self.hi[self.un]+1.e-8),axis=1)
        if np.any(violated):
            best[violated] = self.slow(b,ys[violated])
        return best

