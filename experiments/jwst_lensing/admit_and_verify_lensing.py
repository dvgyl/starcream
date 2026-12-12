"""Rebuild each released model from the raw discovery files. Python standard library only."""
import array
import functools
import hashlib
import json
import math
import re
import statistics
import sys
import time
from fractions import Fraction as F
from pathlib import Path

HERE=Path(__file__).resolve().parent
TARGET=HERE.parents[1]/"datasets/cowls/M25/COSJ100018+022138"
UNIT=10**9
WS=10**10
H=1<<35
NATIVE=1<<38
SIG=[.02*(6/.02)**(j/12) for j in range(13)]
PAT=re.compile(r"(?:0|-?[1-9][0-9]{0,1023})")


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def integer(s):
    require(type(s) is str and PAT.fullmatch(s) is not None,"Invalid canonical integer")
    return int(s)


def dot(x,y):
    require(len(x)==len(y),"Unequal vector lengths")
    return sum(a*b for a,b in zip(x,y))


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read_json(p):
    def pairs(items):
        d=dict(items)
        require(len(d)==len(items),"Duplicate JSON key")
        return d
    return json.loads(p.read_text(),object_pairs_hook=pairs)


def fits(p):
    data=p.read_bytes()
    h={}
    for off in range(0,len(data),80):
        card=data[off:off+80].decode("ascii")
        key=card[:8].strip()
        if key=="END": break
        if card[8:10]=="= ": h[key]=card[10:].split("/")[0].strip()
    pos=((off+80+2879)//2880)*2880
    nr,nc=int(h["NAXIS2"]),int(h["NAXIS1"])
    require(h["BITPIX"]=="-64" and h["NAXIS"]=="2" and "BSCALE" not in h and "BZERO" not in h,"Unknown FITS representation")
    a=array.array("d"); a.frombytes(data[pos:pos+8*nr*nc])
    if sys.byteorder=="little": a.byteswap()
    return [a[i*nc:(i+1)*nc] for i in range(nr)]


def ceildiv(n,d):
    return -((-n)//d)


def sqrt_ceil(x):
    y=math.isqrt(x.numerator//x.denominator)
    return y+int(y*y<x)


def ratio_bounds(value,scale):
    x=F(value)*scale
    return math.floor(x),math.ceil(x)


def stamp_stats(d,valid):
    n=len(d); mid=n//2
    def outer(i,j):
        return valid[i][j] and ((i-mid)**2+(j-mid)**2)*.06**2>3.5**2
    sky=[d[i][j] for i in range(n) for j in range(n) if outer(i,j)]
    med=statistics.median(sky)
    mad=1.4826*statistics.median([abs(v-med) for v in sky])
    stamps=[]
    for i in range(4,n-4,6):
        for j in range(4,n-4,6):
            if not all(outer(i+y,j+x) for y in range(-3,4) for x in range(-3,4)): continue
            ring=[d[i+y][j+x] for y in range(-3,4) for x in range(-3,4) if max(abs(y),abs(x))==3]
            if abs(sum(ring)/24-med)<=2*mad:
                stamps.append([F(d[i+y][j+x]) for y in range(-2,3) for x in range(-2,3)])
    require(len(stamps)>=200,"Insufficient blank sky")
    return max(statistics.variance(col) for col in zip(*stamps)),statistics.variance([r[11]-r[13] for r in stamps])


def params():
    a=(TARGET/"F115W/result/sie_model.results").read_text().split("Maximum Log Likelihood Model:")[1].split("Summary")[0]
    b=(TARGET/"F277W/result/sie_model.results").read_text().split("instances")[-1]
    def num(t,k):
        return float(re.search(r"^\s*"+k+r"\s+([-\d.]+)",t,re.M)[1])
    return [num(a,k) for k in ["centre_0","centre_1","ell_comps_0","ell_comps_1"]]+[num(b,k) for k in ["einstein_radius","gamma_1","gamma_2","grid_offset_0","grid_offset_1"]]


class Admission:
    def __init__(self):
        raw=TARGET/"F277W"
        d,n,mask,k=[fits(raw/(s+".fits")) for s in ["data","noise_map","mask_extra_galaxies","psf_71x71"]]
        good=[[m==0 and math.isfinite(v) and v!=-99 and math.isfinite(e) and e>0 for m,v,e in zip(mr,dr,nr)] for mr,dr,nr in zip(mask,d,n)]
        mid=len(d)//2
        self.off=[(i,j) for i in range(-14,15,2) for j in range(-14,15,2) if 9<=i*i+j*j<=196 and good[mid+i][mid+j]]
        self.pairs=[(self.off.index((i,j)),self.off.index((i,j+2))) for i,j in [(-6,-2),(-6,0),(-2,-6),(0,-6),(2,4),(0,6),(6,-2),(6,0)]]
        bank=read_json(HERE/"bank.json")
        require(bank==dict(offset_yx=list(map(list,self.off)),pairs=list(map(list,self.pairs))),"Bank geometry mismatch")
        self.data=[F(d[mid+i][mid+j]) for i,j in self.off]
        noise=[F(n[mid+i][mid+j]) for i,j in self.off]
        vp,vb=stamp_stats(d,good)
        var=[vp+e*e for e in noise]+[vb+noise[i]**2+noise[j]**2 for i,j in self.pairs]
        q=[F("4.35")]*len(noise)+[F("3.30")]*len(self.pairs)
        self.radii=[sqrt_ceil(v*(qi*UNIT)**2) for qi,v in zip(q,var)]
        # Eight hundredths covers the measured foreground-template residual on the active pixels.
        # A tenth of the largest axial one-pixel data difference is a local shift sensitivity allowance.
        self.sys=[F('.08')+max(abs(F(d[mid+i+u][mid+j+v])-di) for u,v in ((0,1),(1,0),(-1,0),(0,-1)))/10 for (i,j),di in zip(self.off,self.data)]
        self.data += [self.data[i]-self.data[j] for i,j in self.pairs]
        den=max(v.as_integer_ratio()[1] for row in k for v in row)
        self.psf=[[int(F(z)*den) for z in row] for row in k]
        self.kt=sum(map(sum,self.psf))
        self.abskt=sum(abs(v) for row in self.psf for v in row)
        require(len(k)==71 and self.kt>0 and sum(v<0 for row in k for v in row)==349,"Wrong full signed PSF")
        self.rad=14+len(k)//2; nr=2*self.rad+1
        self.conv=[]
        for i,j in self.off:
            self.conv.append([( (self.rad+i+35-y)*nr+self.rad+j+35-x, v)
                        for y,row in enumerate(self.psf) for x,v in enumerate(row) if v])
        self.c=self.coefficients()

    def coefficients(self):
        cy,cx,e0,e1,_,_,g2,oy,ox=params()
        el=math.hypot(e0,e1); q=(1-el)/(1+el)
        pa=math.atan2(e0,e1)/2
        co,si=math.cos(pa),math.sin(pa)
        f=math.sqrt(1-q*q); norm=2*q/((1+q)*f)
        rows=[]
        for i in range(-self.rad,self.rad+1):
            for j in range(-self.rad,self.rad+1):
                rays=[]
                for iy in (-.25,.25):
                    for ix in (-.25,.25):
                        y=(i+iy)*.06-oy; x=(j+ix)*.06-ox
                        dy,dx=y-cy,x-cx
                        u=co*dx+si*dy; v=co*dy-si*dx
                        psi=math.sqrt(q*q*u*u+v*v+1e-8)
                        ax=norm*math.atan(f*u/psi); ay=norm*math.atanh(f*v/psi)
                        axes=[]
                        for c,a,t in [(y-g2*dx,co*ay+si*ax,-dy),(x-g2*dy,co*ax-si*ay,dx)]:
                            # Enclose the binary64 coefficients in source-node units before any box operation.
                            axes.append((ratio_bounds((F(c)+F(3,5))*F(115,6),H),ratio_bounds(-F(a)*F(115,6),H),ratio_bounds(-F(t)*F(115,6),H)))
                        rays.append(axes)
                rows.append(rays)
        return rows

    @functools.cached_property
    def lights(self):
        out=[]
        co,si=math.cos(-1.46573),math.sin(-1.46573)
        for i in range(-self.rad,self.rad+1):
            for j in range(-self.rad,self.rad+1):
                acc=[0]*13
                for iy in range(-2,3):
                    for ix in range(-2,3):
                        y=(i+iy/5)*.06+.00760; x=(j+ix/5)*.06+.01460
                        r2=(co*x+si*y)**2+((co*y-si*x)/.46839)**2
                        for k,s in enumerate(SIG):
                            acc[k]+=math.floor(math.exp(-.5*r2/(s*s))*NATIVE)
                out.append([(z//25,ceildiv(z+25,25)) for z in acc])
        return out

    def effective(self,w):
        n=len(self.off)
        require(len(w)==n+len(self.pairs) and sum(w[:n])==0,"Invalid free sky projection")
        eff=w[:n].copy()
        for v,(i,j) in zip(w[n:],self.pairs):
            eff[i]+=v; eff[j]-=v
        p=[0]*len(self.c)
        for wi,row in zip(eff,self.conv):
            if wi:
                for k,v in row: p[k]+=wi*v
        return eff,p


def rays(rays4,box):
    # Both interval endpoints use integer arithmetic. The denominator is common to b and g.
    b0,b1,g0,g1,den=box
    vals={}
    for ray in rays4:
        factors=[]
        for (cl,cu),(al,au),(tl,tu) in ray:
            ba=(al*b0,al*b1,au*b0,au*b1); gt=(tl*g0,tl*g1,tu*g0,tu*g1)
            lo=cl+(min(ba)+min(gt))//den
            hi=cu+ceildiv(max(ba)+max(gt),den)
            cells=[]
            for j in range(max(0,lo//H),min(24,hi//H+2)):
                hhi=max(0,H-max(lo-j*H,j*H-hi,0))
                if hhi:
                    hlo=max(0,H-max(abs(lo-j*H),abs(hi-j*H)))
                    cells.append((j,hlo,hhi))
            factors.append(cells)
        for iy,yl,yu in factors[0]:
            for ix,xl,xu in factors[1]:
                j=24*iy+ix
                l,u=vals.get(j,(0,0))
                vals[j]=(l+yl*xl,u+yu*xu)
    divisor=4*H**2
    return [(j,(l*NATIVE)//divisor,ceildiv(u*NATIVE,divisor)) for j,(l,u) in vals.items()]


def strings(xs): return [str(x) for x in xs]


def model(A,d,radii,v,pos,eps,B=(),g=(),primal=False):
    return dict(kind="lifted-linear-v1",error_set="box",primal_exact=primal,data_unit_denominator=str(UNIT),
                A=[strings(row) for row in A],B=[strings(row) for row in B],g=strings(g),v=strings(v),d=strings(d),
                radii=strings(radii),epsilon=str(eps),nonnegative=pos)


def provenance():
    manifest=json.dumps(TRUSTED,sort_keys=True,separators=(",",":")).encode("ascii")
    return dict(lens=TARGET.name,band="F277W",mass_model="SIE+ExternalShear",
                raw_manifest_sha256=hashlib.sha256(manifest).hexdigest(),bank_sha256=sha(HERE/"bank.json"))


def rebuild(a,s):
    expected=provenance()
    require(all(s.get(k)==v for k,v in expected.items()),"Unrecognized lens, band, model or raw inputs")
    s={k:v for k,v in s.items() if k not in expected}
    tag=s["type"]
    keys={"point":{"type"},"box":{"type","box_micro","projection"},"peak":{"type","projection","source_region_arcsec"}}
    if tag=="point" and "point_micro" in s: keys["point"].add("point_micro")
    require(tag in keys and set(s)==keys[tag],"Unexpected physical conditions")
    if tag=="peak":
        require(s["source_region_arcsec"]==["-6","6","-6","6"],"Invalid peak domain")
    if tag=="point":
        _,_,_,_,b,g,*_=params()
        b,g=F(b),F(g)
        if "point_micro" in s:
            b,g=[F(integer(z),10**6) for z in s["point_micro"]]
            require(b>0,"Invalid point mass scale")
        den=math.lcm(b.denominator,g.denominator)
        bp,gp=int(b*den),int(g*den)
        box=(bp,bp,gp,gp,den)
        cells=[]; widest=0
        for ray,light in zip(a.c,a.lights):
            ls=rays(ray,box)+[(576+k,l,u) for k,(l,u) in enumerate(light)]
            widest=max(widest,max(u-l for _,l,u in ls))
            cells.append([(j,l) for j,l,u in ls if l])
        rows=[]
        for pixels in a.conv:
            row=[0]*589
            for k,p in pixels:
                for j,lo in cells[k]: row[j]+=p*lo
            rows.append(row)
        rows+= [[x-y for x,y in zip(rows[i],rows[j])] for i,j in a.pairs]
        A=[[int(round(F(x*UNIT,NATIVE*a.kt))) for x in row]+[UNIT*int(i<len(a.off))] for i,row in enumerate(rows)]
        # A bound on the sum of coefficients applies only to the exhibited witness.
        cap=32
        eps=math.ceil(cap*(2*F(widest*UNIT*a.abskt,NATIVE*a.kt)+F(1,2))+F(1,2))
        return model(A,[round(d*UNIT) for d in a.data],a.radii,[0]*590,[True]*589+[False],eps,
                     [[1]*589+[0]],[cap],True)
    require(tag in ("box","peak"),"Unknown claim type")
    w=list(map(integer,s["projection"]))
    eff,p=a.effective(w)
    den=a.kt*NATIVE*WS
    cone=[0]*589
    if tag=="box":
        box=list(map(integer,s["box_micro"]))+[10**6]
        require(0<box[0]<box[1] and box[2]<box[3],"Invalid box")
    for idx,weight in enumerate(p):
        if not weight: continue
        ls=rays(a.c[idx],box) if tag=="box" else []
        ls.extend((576+k,l,u) for k,(l,u) in enumerate(a.lights[idx]))
        for j,lo,hi in ls:
            cone[j]+=weight*(hi if weight>0 else lo)
    row=[ceildiv(x*UNIT,den) for x in cone]
    radius=ceildiv(dot(list(map(abs,w)),a.radii),WS)+math.ceil(dot(list(map(abs,eff)),a.sys)*UNIT/WS)
    d=math.floor(dot(w,a.data)*UNIT/WS)
    if tag=="peak":
        # Every padded detector tile is contained in f^-1([-6,6]^2) for this mass.
        # The bound uses |a| < 2 and the induced infinity norm of the shear.
        cy,cx,_,_,b,g1,g2,oy,ox=params()
        r=(a.rad+.5)*.06+max(abs(oy),abs(ox))
        require(r+2*b+(abs(g1)+abs(g2))*(r+max(abs(cy),abs(cx)))<6,"Exterior sign unavailable")
        J=ceildiv(sum(max(0,z) for z in p)*UNIT,a.kt*WS)
        row=[J]+row[576:]
        # Multiplication of this model row by w=1 proves J*T >= margin.
        return model([row+[0,-UNIT]],[d],[radius],[J]+[0]*15,[True]*14+[False,True],1)
    # The final nonnegative slack converts the one-sided enclosure to a lifted equality.
    return model([row+[0,-UNIT]],[d],[radius],[0]*591,[True]*589+[False,True],1)


def kernel(m,c):
    require(m["kind"]=="lifted-linear-v1" and m["error_set"]=="box" and c["schema"]=="StarcreamCertificate/v1","Unexpected schema")
    v=list(map(integer,m["v"])); pos=m["nonnegative"]; n=len(v)
    require(len(pos)==n and all(type(b) is bool for b in pos),"Invalid cone flags")
    require(integer(m["data_unit_denominator"])>0,"Invalid data unit")
    A,B=[[list(map(integer,row)) for row in m[key]] for key in ("A","B")]
    d,g,r=[list(map(integer,m[key])) for key in ("d","g","radii")]
    eps=integer(m["epsilon"])
    require(len(d)==len(A)==len(r) and len(g)==len(B) and all(len(row)==n for row in A+B),"Invalid dimensions")
    require(eps>=0 and min(r)>=0,"Invalid error budget")
    if c["kind"]=="feasible":
        require(m["primal_exact"] is True,"Invalid primal model")
        x=list(map(integer,c["x"])); den=integer(c["x_denominator"])
        require(len(x)==n and den>0 and all(y>=0 or not b for y,b in zip(x,pos)),"Invalid primal signs")
        require(all(dot(row,x)<=den*z for row,z in zip(B,g)),"Primal side constraint failed")
        require(all(abs(dot(row,x)-z*den)+eps*den<=ri*den for row,z,ri in zip(A,d,r)),"Primal data constraint failed")
        return
    require(c["kind"]=="lower","Unsupported claim kind")
    w=list(map(integer,c["w"])); lam=list(map(integer,c["multipliers"])); cn,cd=map(integer,c["claim"])
    require(len(w)==len(A) and len(lam)==len(B) and all(z>=0 for z in lam) and cd>0 and cn>0,"Invalid dual claim")
    for j in range(n):
        slack=v[j]+sum(z*row[j] for z,row in zip(lam,B))-sum(z*row[j] for z,row in zip(w,A))
        require(slack>=0 if pos[j] else slack==0,f"Invalid dual column {j}")
    margin=dot(w,d)-dot(lam,g)-sum(abs(z)*(eps+t) for z,t in zip(w,r))
    require(margin*cd>=cn,"Insufficient dual margin")


def budget(a,w):
    eff=w[:len(a.off)].copy()
    for z,(i,j) in zip(w[len(a.off):],a.pairs):
        eff[i]+=z; eff[j]-=z
    stat=ceildiv(dot(list(map(abs,w)),a.radii),WS)
    systematic=math.ceil(dot(list(map(abs,eff)),a.sys)*UNIT/WS)
    return dict(detector_w=strings(eff),weight_denominator=str(WS),error_support_upper=str(stat),
                delta_sys_upper=str(systematic),data_unit_denominator=str(UNIT))


def main():
    start=time.perf_counter()
    release=read_json(HERE/"release.json")
    require(release["raw_sha256"]==TRUSTED,"Unrecognized raw manifest")
    for name,expected in TRUSTED.items():
        require(sha(TARGET/name)==expected,"Raw digest mismatch: "+name)
    require(sha(HERE/"bank.json")==release["bank_sha256"],"Bank hash mismatch")
    a=Admission(); timings=[]
    for entry in release["claims"]:
        t=time.perf_counter()
        m=read_json(HERE/entry["model"]); c=read_json(HERE/entry["certificate"])
        require(sha(HERE/entry["model"])==c["model_sha256"],"Model hash mismatch")
        s=m["physical"]; require(s==c["physical"],"Condition mismatch")
        expected=rebuild(a,s)
        require({k:v for k,v in m.items() if k!="physical"}==expected,"Physical model mismatch")
        require(c["kind"]==("feasible" if s["type"]=="point" else "lower"),"Condition and claim kind disagree")
        if s["type"]!="point":
            require(c["budget"]==budget(a,list(map(integer,s["projection"]))),"Detector witness or budget mismatch")
            require(c["u_pix"]+c["lambda_bank"]==s["projection"] and len(c["u_pix"])==len(a.off),"Invalid error decomposition")
            require(c["w"]==["1"] and c["multipliers"]==[],"Invalid projected witness")
        warm=time.perf_counter(); kernel(m,c)
        timings.append(dict(claim=entry["certificate"],kernel_ms=1000*(time.perf_counter()-warm),admission_s=time.perf_counter()-t))
    print(json.dumps(dict(verified=timings,end_to_end_s=time.perf_counter()-start),indent=2))


# The release script pins the identities of the selected files below.

TRUSTED={
    "info.json": "7ce741e39ed4a2ca50307ad2d20acc212b98582e27526f404d523c5ddb152934",
    "positions.json": "bf7b3c6b3faf0896dc1eb7da57df3e6c22e21359c77ed99e32e315ee7b8c4bb2",
    "F115W/result/sie_model.results": "a1096e5f07058f3fe0f34af6ef1d92ba8c518c79f144d36ecf4cf9cd51f755f4",
    "F277W/result/sie_model.results": "b98fad83274230c7a260df71a948a22a0955835614d1b1f9bcaeb63167684ff9",
    "F277W/data.fits": "9633efb1b40df349972b8a6b1036a2b9630a732d726aff272eb809685505ea6c",
    "F277W/noise_map.fits": "183a6efe134b63b0999957f2d57cfb617faef1fc7f3bf37b61aed3f4231d333b",
    "F277W/mask_extra_galaxies.fits": "7e20b820561b5af57818dcd2c67f2f2c12ae91c2e74df6b24c2d8510152e467e",
    "F277W/psf_71x71.fits": "8e91eafecf4a8b2967ef7c9588b7e721f7f75bde653b94bb679432cecc9e8c59",
    "F277W/psf.fits": "bae18482fbf3eae99cdc5eac84da41a4d556cf644c42b5b170d07b9843c0a721",
    "F277W/result/lens_light.fits": "0a764edddb5bdb89b693aa4579d775e03a025d0dda238ccd0b5b462439557d49"
}

if __name__=="__main__": main()
