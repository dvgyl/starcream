"""Read exactly the four approved F277W files and the frozen measurement record."""
import os,sys,json,runpy
import numpy as np
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
R=Path(os.environ['ROOT'])
LAB=R/'pre-hackathon-research'
NINE=LAB/'ninth-round'/'research-only'
SIX=LAB/'sixth-round'/'research-only'
L=runpy.run_path(str(SIX/'localization.py'))
C=runpy.run_path(str(NINE/'corruption.py'))
T=C['T']
hashes,raw=L['data'](R)
offsets,pairs,V,S,Radii,K,total=raw
assert len(hashes)==5 and len(V)==6680
B=[s+F(r,10**9) for s,r in zip(S,Radii[:6680],strict=True)]
J=[K,np.maximum(K,0)]
KM=[np.asarray(kernel,dtype=float)/float(sum(kernel.flat)) for kernel in J]
idx=np.array(offsets).T+50
def get_means(cache=False):
    path=Path('means.npy')
    if cache and path.exists():return np.load(path)
    means,_=C['fields']['fields'](L)
    if cache:np.save(path,means)
    return means
def floating(means):
    from scipy.signal import fftconvolve
    x=means.mean(axis=-1)/T
    fields=[]
    for k in KM:
        c=fftconvolve(x,k[:,:,None,None],mode='valid',axes=(0,1))
        fields.append(c[tuple(idx)])
    return np.stack(fields,axis=1).transpose(0,1,3,2).reshape(len(V),4,13)
if __name__=='__main__':
    print('limits',float(min(B)),float(max(B)),flush=True)
    means=get_means(True)
    print('fields',means.shape,sha256(means.astype('>i8').tobytes()).hexdigest(),flush=True)
    A=floating(means)
    print('columns',A.shape,A.min(),A.max(),flush=True)
    np.save('cols.npy',A)
