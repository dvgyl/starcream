"""Compare the integer rectangle scan with exhaustive enumeration on small grids."""
import ctypes as ct
from pathlib import Path
import subprocess
import tempfile
import numpy as np

if not __debug__:
    raise RuntimeError('Enable assertions.')
header=Path(__file__).resolve().with_name('peak.hpp')
with tempfile.TemporaryDirectory() as tmp:
    binary=Path(tmp)/'scan.so'
    subprocess.run(['clang++','-std=c++17','-O2','-x','c++','-fPIC','-shared',str(header),'-o',str(binary)],check=True)
    lib=ct.CDLL(str(binary))
P=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
lib.peak_rect.argtypes=[ct.c_int,ct.c_int,P,P,P,P]
lib.peak_rect.restype=None
rng=np.random.default_rng(117)
tests=0
def pref(M):
    return np.pad(M,((1,0),(1,0))).cumsum(axis=0).cumsum(axis=1)
def get(A,e,f,g,h):
    if e>f or g>h:
        return 0
    return A[f+1,h+1]-A[e,h+1]-A[f+1,g]+A[e,g]
for n in range(1,12):
    for k in range(0,min(4,(n+1)//2)):
        for rep in range(5):
            p,b=[pref(rng.integers(0,30,size=(n,n))) for t in range(2)]
            spans=np.sort(rng.integers(0,n,size=(20,2)),axis=1)
            t=np.zeros((2,n+1),dtype=np.int64)
            for i,j in spans:
                t[0,i+1:]+=1
                t[1,j+1:]+=1
            cover={(l,h):sum(a<=h and c>=l for a,c in spans)
                   for l in range(n) for h in range(l,n)}
            def val(i,j,l,h):
                return get(p,i,j,l,h)-get(b,i+k,j-k,l+k,h-k)+cover[l,h]
            v=max([0]+[val(i,j,l,h) for i in range(n) for j in range(i,n) for l in range(n) for h in range(l,n)])
            res=np.zeros(6,dtype=np.int64)
            lib.peak_rect(n,k,p,b,t,res)
            assert v==res[0] and (v==0 or v==val(*res[2:6])),(n,k,res,v)
            tests+=1
print('Passed',tests,'comparisons.')
