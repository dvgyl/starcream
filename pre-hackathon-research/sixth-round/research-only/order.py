"""Check the power of the signed fraction in a nonnegative right inverse."""
import argparse
from collections import deque
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import runpy

import numpy as np

HERE=Path(__file__).resolve().parent
O=runpy.run_path(str(HERE/'oblique.py'))
edge=O['edge']
require=edge['require']
RECORD='pre-hackathon-research/second-round/records/lensing-extended-aperture.json'
HASH='6233610ab0dd2dcec926f951b5f806c9e32eae29307877ff8078ed79ce550463'
N=256
ZERO=128
Y,X=np.mgrid[-128:128,-128:128]
INPUT=(np.maximum(abs(Y),abs(X))<=85)
SQUARE=(np.maximum(abs(Y),abs(X))<=50)
DISK=(Y*Y+X*X<=2500)


def pack(image):
    return int.from_bytes(np.packbits(image,bitorder='little').tobytes(),'little')


def unpack(bits):
    return np.unpackbits(np.frombuffer(bits.to_bytes(N*N//8,'little'),np.uint8),
                         bitorder='little').reshape(N,N).astype(bool)


def union(image,offsets):
    covered=0
    for delta in offsets:
        covered|=image<<delta if delta>=0 else image>>(-delta)
    return covered


def peel(rows,kernel):
    # Every shifted coordinate stays within the zero-padded 256 by 256 array.
    active=pack(rows)
    allowed=pack(INPUT)
    exposed_before=0
    pos=[-N*i-j for (i,j),v in kernel.items() if v>0]
    neg=[N*i+j for (i,j),v in kernel.items() if v<0]
    d=np.zeros((N,N),dtype=np.int32)
    b=np.zeros_like(d)
    k=0
    counts=[]
    while active:
        free=allowed&~union(active,pos)
        require(exposed_before&~free==0,'lost exposure')
        new=free&~exposed_before
        removable=active&union(new,neg)
        require(removable>0,'stalled elimination')
        b[unpack(new)]=k
        k+=1
        d[unpack(removable)]=k
        counts.append(removable.bit_count())
        active^=removable
        exposed_before=free
    b[unpack(allowed&~exposed_before)]=k
    require(np.array_equal(rows,d>0),'output coverage')
    return d,b,counts


def leading(d,b,kernel,keep):
    # Check the two depth equations directly with offset slices.
    m=d[78:179,78:179]
    required=np.zeros_like(b)
    chosen=np.full_like(m,10**6)
    columns=[[] for _ in range(N*N)] if keep else None
    for (i,j),v in kernel.items():
        y=slice(78-i,179-i)
        x=slice(78-j,179-j)
        negative=int(v<0)
        candidate=b[y,x]+negative
        if negative:
            np.minimum(chosen,candidate,out=chosen)
        else:
            np.maximum(required[y,x],m,out=required[y,x])
        if keep:
            ys,xs=np.where((m>0)&(candidate==m))
            for a,c in zip(ys,xs,strict=True):
                row=N*(78+int(a))+78+int(c)
                columns[row-N*i-j].append(2*row+negative)
    require(np.array_equal(required,b),'positive depth equation')
    require(np.array_equal(chosen[m>0],m[m>0]),'negative depth equation')
    return columns


def certificate(columns,d):
    # A node represents a signed coordinate vector. A column is useful once
    # the unwanted terms can all be cancelled by previous nodes.
    pending=[[] for _ in range(2*N*N)]
    missing=[0]*(N*N)
    work=deque()
    for u,col in enumerate(columns):
        y,x=divmod(u,N)
        if not col or (y-ZERO)**2+(x-ZERO)**2<36**2:
            continue
        missing[u]=len(col)
        for key in col:
            pending[key^1].append(u)
        if len(col)==1:
            work.append(u)
    generated=set()
    steps=[]
    while work:
        u=work.popleft()
        for key in columns[u]:
            if key in generated or (missing[u] and (key^1) in generated):
                continue
            steps.append((key,u))
            generated.add(key)
            for col in pending[key]:
                missing[col]-=1
                if missing[col]<=1:
                    work.append(col)
    return steps


def verify_steps(steps,columns,d,kernel,b):
    # Check the witnesses again, without the queue or its counters.
    height={}
    rows=set(map(int,np.flatnonzero(d)))
    used=set()
    for key,u in steps:
        row=key//2
        y,x=divmod(u,N)
        require(row in rows and key not in height,'new coordinate')
        require(INPUT[y,x] and (y-ZERO)**2+(x-ZERO)**2>=36**2,'support')
        used.add(u)
        col=columns[u]
        require(key in col and len(col)==len(set(col)),'pivot')
        a,c=divmod(row,N)
        sign=int(kernel[a-y,c-x]<0)
        require(key%2==sign and d[a,c]==b[y,x]+sign,'pivot sign')
        deps=[other^1 for other in col if other!=key]
        require(all(i in height for i in deps),'cancellation order')
        height[key]=1+max([0]+[height[j] for j in deps])
    require(set(height)=={2*r+s for r in rows for s in (0,1)},'both signs on all coordinates')
    encoded=''.join(f'{key} {u}\n' for key,u in steps).encode('ascii')
    return {'generated_signed_coordinates':len(steps),'height':max(height.values()),
            'distinct_pivots':len(used),'steps_sha256':sha256(encoded).hexdigest()}


def input_data(root):
    K=edge['kernel'](root)
    kernel={(i-35,j-35):v for i,row in enumerate(K) for j,v in enumerate(row) if v}
    require(all(abs(i)<=34 and abs(j)<=34 for i,j in kernel),'tap support')
    raw=(root/RECORD).read_bytes()
    require(sha256(raw).hexdigest()==HASH,'measurement order')
    ext=json.loads(raw)
    measured=np.zeros((N,N),dtype=bool)
    for i,j in ext['measurements']['offsets']:
        require(type(i) is int and type(j) is int and i*i+j*j<=2500,'measurement index')
        measured[ZERO+i,ZERO+j]=True
    require(measured.sum()==6680 and not (measured&~DISK).any(),'observed set')
    return kernel,measured


def work_case(rows,kernel,upper):
    d,b,counts=peel(rows,kernel)
    cols=leading(d,b,kernel,upper)
    h=int(d.max())
    require(int(b[INPUT&DISK].min())>=1,'every inner input has positive contact')
    result={'pixels':int(rows.sum()),'exponent':h,'largest_depth_example':
            (np.argwhere(d==h)[0]-ZERO).tolist(),'layers':counts,
            'depths_sha256':sha256(d.astype('>i4').tobytes()+b.astype('>i4').tobytes()).hexdigest(),
            'lower_constant_power_of_ten':15-12*h}
    if upper:
        steps=certificate(cols,d)
        check=verify_steps(steps,cols,d,kernel,b)
        bound=16*check['height']+5
        check['leading_norm_power_of_ten']=bound
        check['all_fractions_upper_constant_power_of_ten']=9000+(bound+1)*(617-h)
        result.update(check)
    return result


def main():
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    p.add_argument('output',type=Path)
    args=p.parse_args()
    kernel,measured=input_data(args.root)
    signed=sum(kernel.values())
    positive=sum(v for v in kernel.values() if v>0)
    require(0<signed<positive,'signed kernel')
    rho=(positive-signed)/signed
    smallest=min(abs(t)/(positive if t>0 else signed) for t in kernel.values())
    require(smallest>F('1e-15') and rho<F('1e-3'),'coefficient bounds')
    for sign in (1,-1):
        O['verify'](sign,kernel,signed,positive)
    edge['geometry']()
    require(F('.06')*(36-F('1.415')/2)-F('.089')>2,'outer inputs')
    summary={'scope':'Pre-event. Uniform minimum nonnegative input peak for arbitrary detector arrays of maximum absolute value one. Foreground and sky are zero. Exact outputs. Positive signed fraction.',
             'hashes':{edge['PATH']:edge['HASH'],RECORD:HASH,**{q.name:sha256(q.read_bytes()).hexdigest()
                   for q in (Path(__file__),HERE/'signed_rows.py',HERE/'oblique.py')}},
             'minimum_scaled_tap':str(smallest),'negative_mass':str(rho),'input_min_radius_pixels':36}
    for name,rows in [('square',SQUARE),('disk',DISK),('measured',measured)]:
        info=work_case(rows,kernel,name!='measured')
        summary[name]=info
        print(name,info['pixels'],info['exponent'],info.get('height'),flush=True)
    require(summary['measured']['exponent']==summary['disk']['exponent'],'subset upper bound')
    summary['measured']['upper_proof']='Extend the target by zeros to the full disk.'
    args.output.write_text(json.dumps(summary,sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    main()
