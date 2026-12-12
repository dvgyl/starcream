"""Seek detector weights that work with both midpoint and area foreground models."""
import runpy
import itertools
from pathlib import Path
import json
import sys
from tempfile import TemporaryDirectory
import math
def main(root,projection,output):
    solver=runpy.run_path(str(projection/'search.py'))
    shared=solver['shared']
    check=solver['check']
    np=solver['np']
    model=solver['model'](root)
    y,x=(np.array(model['supports'])*.06).T
    co=math.cos(1.46573);si=math.sin(1.46573)
    sigmas=.02*300**(np.arange(13)/12)
    fg=np.zeros((len(y),13))
    t,a=np.polynomial.legendre.leggauss(14)
    for i,j in itertools.product(range(14),repeat=2):
        Y=y+t[i]*.03+.00760
        X=x+t[j]*.03+.01460
        r=(co*X-si*Y)**2+((co*Y+si*X)/.46839)**2
        fg+=a[i]*a[j]*.25*np.exp(-.5*r[:,None]/sigmas[None,:]**2)
    model['fg']=np.vstack([model['fg'],fg.T@model['P']])
    widths=[(10,10),(25,50),(40,40),(50,100),(60,120),(80,80),(100,100),(250,500)]
    axes=[2,4,8,16,32]
    levels=[[] for _ in widths]
    with TemporaryDirectory() as temp:
        lib=shared['bind'](temp)
        for n in axes:
            for rows,data in zip(levels,solver['per_grid'](model,lib,widths,n)):
                rows.append(data)
            print(n,flush=True)
    candidates=[]
    for width,stack in zip(widths,levels):
        # For each entry retain the larger of the finest estimate and its extrapolation.
        delta=(stack[-1]-stack[-2])/3
        stack.append(stack[-1]+np.maximum(0,delta))
        for proof in model['proofs']:
            allowed=set(map(tuple,proof['new_offsets']))
            r=solver['solve'](model,np.vstack(stack),allowed)
            r.update({'width_micro':width,'allowed':len(allowed)})
            print(width,len(allowed),r.get('estimate'),len(r.get('new_offsets',[])),flush=True)
            candidates.append(r)
    file=Path(__file__)
    record={'scope':'Numerical search. Use a separate proof for each optical model.',
        'source_sha256':{**{name:check['digest'](projection/name) for name in ['search.py','shared.py','shared.c','columns.c','check.py']},file.name:check['digest'](file)},
        'inputs':{str(p):d for p,d in check['INPUT'].items()},'axes':axes,
        'foreground_rules':['Five midpoints per axis','Fourteen Gauss-Legendre samples per axis'],
        'solutions':candidates,'scipy':solver['scipy'].__version__}
    with output.open('x') as f:
        json.dump(record,f,separators=(',',':'),sort_keys=True)
        f.write('\n')
if __name__=='__main__':
    if len(sys.argv)!=4 or not __debug__:
        sys.exit('Use python3 -IB area_search.py PROJECT_ROOT PROJECTION_SOURCES NEW_OUTPUT_PATH')
    main(*map(Path,sys.argv[1:]))
