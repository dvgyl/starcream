"""Check every native pixel of a dense witness by exact integer convolution."""
import array
import hashlib
import itertools
import json
import math
import sys
import zlib
from fractions import Fraction as F

def convolve_rows(scene,taps,n,side):
    # Treat each row as the coefficients of a polynomial. The digit width prevents carries.
    width=max(1,((max(scene)*sum(abs(v) for v in taps)).bit_length()+7)//8)
    def pack(vals):return int.from_bytes(b"".join(int(v).to_bytes(width,"little") for v in vals),"little")
    rows=[pack(scene[y*n:(y+1)*n]) for y in range(n)]
    kp=[pack(max(0,v) for v in taps[y*side:(y+1)*side]) for y in range(side)]
    km=[pack(max(0,-v) for v in taps[y*side:(y+1)*side]) for y in range(side)]
    size=(n+side-1)*width;h=side//2
    for y in range(n):
        pos=neg=0
        for i in range(max(0,y+h-n+1),min(side,y+h+1)):
            val=rows[y+h-i];pos+=val*kp[i];neg+=val*km[i]
        a=pos.to_bytes(size,"little");b=neg.to_bytes(size,"little")
        yield [int.from_bytes(a[k:k+width],"little")-int.from_bytes(b[k:k+width],"little") for k in range(h*width,(h+n)*width,width)]

def scores(field,kind,ph):
    from admit import OUT,ROOT,check,contains,format_model,pair,algebra,vec
    n=field.n;m=n//2;lens=field.lens;band=field.band
    path=OUT/"dense_scenes"/(lens+"_"+band+".u32le.zlib")
    encoded=path.read_bytes();source=array.array("I");source.frombytes(zlib.decompress(encoded))
    if sys.byteorder!="little":source.byteswap()
    check(source.itemsize==4 and len(source)==n*n,"Incomplete dense sky")
    check(all(source[i]==0 for i,flag in enumerate(field.coverage) if not flag),"Exterior flux in witness")
    sky=ph["sky_micro"]
    check(type(sky) is int and abs(sky-field.sky)<=field.rho,"Sky outside interval")
    root=ROOT/"datasets/cowls/M25"/lens
    coords=json.loads((root/"positions.json").read_text(),parse_float=F)
    if isinstance(coords,dict):coords=coords["arguments"]["values"]["array"]
    a,b=max(itertools.combinations(coords,2),key=lambda k:sum((u-v)**2 for u,v in zip(*k)))
    cell=F(15,1000);half=min(12,max(abs(u-v) for u,v in zip(a,b))//(3*cell))
    step=2 if band=="F150W" else 4
    flux=[]
    for loc in [a,b]:
        centers=[round(v/cell) for v in loc]
        def overlap(index,k):
            lo=(2*(index-m)-1)*step
            return max(0,min(2*(k+half),lo+2*step)-max(2*(k-half),lo))
        ty=[(i,overlap(i,centers[0])) for i in range(n) if overlap(i,centers[0])]
        tx=[(i,overlap(i,centers[1])) for i in range(n) if overlap(i,centers[1])]
        check(all(field.mask[yy*n+xx]==0 for yy,_ in ty for xx,_ in tx),"Extra object within dense aperture")
        flux.append(sum(ay*ax*source[yy*n+xx] for yy,ay in ty for xx,ax in tx))
    p,q=ph["ratio"];check(all(type(x) is int and x>0 for x in (p,q)),"Invalid colour ratio")
    defect=q*flux[0]-p*flux[1];check(defect==0 and min(flux)>0,"Colour equality failed")
    scene=list(source);R=field.host_radius
    for yy in range(-R+1,R):
        for xx in range(-R+1,R):
            u=R**2-yy**2-xx**2
            if u>0:scene[(m+yy)*n+m+xx]+=(field.host_peak*u*u+R**4//2)//R**4
    taps=field.taps if kind=="signed" else [max(0,v) for v in field.taps];norm=sum(taps)
    best_num=-1;best_den=1;bank=[0]*len(field.rows);seen=0
    for y,computed in enumerate(convolve_rows(scene,taps,n,field.side)):
        prefix=[0];acc=0
        for x,value in enumerate(computed):
            v=value+sky*norm;acc+=v;prefix.append(acc);i=y*n+x
            if not field.coverage[i] or field.mask[i]!=0:continue
            seen+=1;d=field.counts[i]*norm;e=(6*field.sigmas[i]-1)*norm;dist=abs(v-d)
            check(dist<=e,"Native pixel residual exceeds its radius")
            if dist*best_den>best_num*e:
                best_num,best_den=dist,e;pix=(y,x);vals=[v,d,e]
        for j,(y0,y1,x0,x1) in enumerate(field.rect):
            if y0<=y<y1:bank[j]+=prefix[x1]-prefix[x0]
    ratios=[];allvals=[]
    for observed,(count,data,radius) in zip(bank,field.rows):
        d=(data+count*field.sky)*norm;r=(radius-2*count)*norm
        check(abs(observed-d)<=r,"Dense witness misses a detector rectangle")
        ratios.append(F(abs(observed-d),r));allvals.append([observed,d,r])
    j=max(range(len(bank)),key=ratios.__getitem__);ret=[vals,allvals[j]]
    key=f"{lens}_{band}_pixels_{kind}"
    phys=dict(experiment="m25_pixels",lens=lens,band=band,psf=kind,raw_sha256=field.hashes,
              scene_sha256=hashlib.sha256(encoded).hexdigest(),sky_micro=sky,ratio=[p,q],retained_pixel_yx=list(pix),retained_rectangle=j)
    truth=format_model(key,phys,[0],[[row[0]] for row in ret],[row[1] for row in ret],[row[2] for row in ret],
                       [[1],[-1],[defect],[-defect],[-flux[1]]],[1,-1,0,0,-1],[True],True)
    model,cert=pair(key);check(truth==model,"Dense witness compression mismatch "+key)
    return key,str(algebra(model,cert)),(p,q),dict(pixels=seen,max_pixel_fraction=float(F(best_num,best_den)),
                max_bank_fraction=float(ratios[j]),apertures_native=[float(F(v,((2*step)**2)*10**6)) for v in flux])
