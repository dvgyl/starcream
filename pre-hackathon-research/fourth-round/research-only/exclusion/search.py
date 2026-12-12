"""Search for replacement detector weights on the same detector supports."""
from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as F
from collections import defaultdict
import math
import json
import runpy
import itertools
import sys

G=Path(__file__).resolve().parent
shared=runpy.run_path(str(G/'shared.py'))
check=shared['check']
np=shared['np']
from scipy.optimize import linprog
import scipy

def model(root):
    records,images=check['load'](root)
    ref,extended,*proofs=records
    data,noise,mask,psf=images
    det,stats=check['detector'](data,noise,mask,ref,extended)
    points,pairs,values,radii,limits=det
    kernel,total=check['kernel'](psf)[0]
    terms=[]
    for k,w in enumerate(proofs):
        row=w['witness']
        for i,j,q in row['w']:
            t=(points.index((i,j)),1 if q>0 else -1)
            if t not in terms:terms.append(t)
        for a,q in enumerate(row['w8']):
            if q:
                t=(len(points)+a,1 if q>0 else -1)
                if t not in terms:terms.append(t)
    coords=set()
    mappings=[]
    basis=[]
    for t,sign in terms:
        mapping=defaultdict(int)
        rows=[(t,sign)] if t<len(points) else [(r,(-1)**i*sign) for i,r in enumerate(pairs[t-len(points)])]
        for z,s in rows:
            i,j=points[z]
            for q,h in enumerate(kernel):
                y,x=divmod(q,71)
                mapping[i+35-y,j+35-x]+=s*h
        coords.update(mapping)
        mappings.append(mapping)
        fee=sign*values[t]-F(radii[t],10**9)-sum(limits[z] for z,s in rows)
        W=sign if t<len(points) else 0
        basis.append((float(fee+F(15*W,1000)),W))
    coords=sorted(coords)
    P=np.array([[m.get(p,0)/total for m in mappings] for p in coords])
    basis=np.array(basis)
    cos=math.cos(1.46573)
    sin=math.sin(1.46573)
    fg=np.zeros((len(coords),13))
    sigmas=np.array([.02*300**(m/12) for m in range(13)])
    offsets=np.array(coords)
    for a,b in itertools.product(range(-2,3),repeat=2):
        y=.06*(offsets[:,0]+a/5)+.00760
        x=.06*(offsets[:,1]+b/5)+.01460
        r=(cos*x-sin*y)**2+((cos*y+sin*x)/.46839)**2
        fg+=np.exp(-.5*r[:,None]/sigmas[None,:]**2)/25
    return dict(terms=terms,points=points,pairs=pairs,supports=coords,P=P,basis=basis,fg=fg.T@P,proofs=proofs)

def per_grid(model,lib,widths,n):
    count=len(widths)
    native=np.array(widths,dtype=np.int32)
    volume=np.empty((count,784,4),dtype=np.int64)
    indices=[]
    cols=[]
    data=[]
    for p,(i,j) in enumerate(model['supports']):
        lib.coherent(i,j,n,count,native.ctypes.data,volume.ctypes.data)
        z=np.flatnonzero(np.any(volume[:,:,3],axis=0))
        if z.size:
            indices.extend([p]*z.size)
            cols.extend(z.tolist())
            data.append(volume[:,z,:])
    stack=np.concatenate(data,axis=1).astype(float)/check['DEN']
    from scipy.sparse import csr_matrix
    Y=np.asarray(cols)
    X=np.asarray(indices)
    results=[]
    for values in stack:
        C,A,B,E=[csr_matrix((v,(Y,X)),shape=(784,len(model['supports'])))@(abs(model['P']) if h==3 else model['P']) for h,v in enumerate(values.T)]
        result=np.vstack([C+s*A+t*B+E for s,t in itertools.product((-1,1),repeat=2)])
        results.append(result)
    return results

def solve(model,rows,allowed):
    active=[i for i,(t,sgn) in enumerate(model['terms']) if t<588 or t>=len(model['points']) or model['points'][t] in allowed]
    N=len(active)
    fee,W=model['basis'][active].T
    M=np.vstack([model['fg'][:,active],rows[:,active]])
    A=np.vstack([np.column_stack([M,-np.ones(len(M))]),np.r_[W,0]])
    gamma=10000
    scale=np.ones(N+1)
    scale[-1]=.001
    objective=np.r_[-fee,32]
    result=linprog(gamma*objective*scale,A_ub=gamma*A*scale,b_ub=np.zeros(len(A)),
        bounds=[(0,1)]*N+[(0,None)],method='highs-ds',options={'threads':1,'parallel':False})
    if not result.success:
        return {'status':result.message}
    w=[]; w8=[0]*8
    for z,v in zip(active,result.x[:N]):
        t,sgn=model['terms'][z]
        q=round(sgn*v*10**10)
        if not q:continue
        if t<len(model['points']):w.append([*model['points'][t],q])
        else:w8[t-len(model['points'])]=q
    w.sort()
    return {'status':'candidate','estimate':-result.fun/gamma,'new_offsets':sorted([[i,j] for i,j,n in w if i*i+j*j<9 or i*i+j*j>196]),
        'witness':{'N':28,'cap':32,'free':False,'w':w,'w8':w8}}

def main():
    if len(sys.argv)!=3 or not __debug__:
        sys.exit('Use python3 -IB search.py PROJECT_ROOT NEW_OUTPUT_PATH')
    path=Path(sys.argv[2])
    assert not path.exists()
    model0=model(Path(sys.argv[1]))
    widths=[(10,10),(25,50),(40,40),(50,100),(110,110),(140,140),(140,280),(250,500)]
    axes=[2,4,8,16,32]
    matrices=[[ ] for w in widths]
    with TemporaryDirectory() as temp:
        lib=shared['bind'](temp)
        for n in axes:
            for a,b in zip(matrices,per_grid(model0,lib,widths,n)):a.append(b)
            print(n,flush=True)
    solutions=[]
    for w,levels in zip(widths,matrices):
        rows=np.vstack(levels)
        for proof in model0['proofs']:
            allowed=set(map(tuple,proof['new_offsets']))
            r=solve(model0,rows,allowed)
            r.update({'width_micro':w,'allowed':len(allowed)})
            print(w,len(allowed),r.get('estimate'),len(r.get('new_offsets',[])),flush=True)
            solutions.append(r)
    record={'scope':'Numerical search only. Each candidate needs an independent integer check.',
        'axes':axes,'source_sha256':{name:check['digest'](G/name) for name in ['search.py','shared.py','shared.c','columns.c','check.py']},
        'input_sha256':{str(k):v for k,v in check['INPUT'].items()},'scipy':scipy.__version__,
        'solutions':solutions}
    with path.open('x') as f:
        json.dump(record,f,separators=(',',':'),sort_keys=True)
        f.write('\n')
    print(check['digest'](path))
if __name__=='__main__':main()
