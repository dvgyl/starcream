"""Rebuild the physical models and check the witnesses using standard Python."""
import hashlib
import itertools
import json
import math
import re
from fractions import Fraction as F
from pathlib import Path

from rawfits import read,sha

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[1]
LENSES=("COSJ095920+015851","COSJ095921+020638","COSJ095953+023319","COSJ100018+022138","COSJ100025+015245","COSJ100028+021928","COSJ100119+014849")
BANDS=("F150W","F277W")
HST={"F336W":("wfc3_uvis",[72,79],[58,105]),"F438W":("wfc3_uvis",[72,79],[58,105]),
     "F814W":("acs_wfc",[67,82],[53,108]),"F160W":("wfc3_ir",[68,82],[54,108])}
HOSTS=("circular","elliptical","m34","m134")
Q=10**6
D=10**5
PQ=10**8

def check(test,msg):
    if not test: raise ValueError(msg)
def strict(path):
    def obj(pairs):
        out=dict(pairs);check(len(out)==len(pairs),"Duplicate JSON key");return out
    return json.loads(path.read_text(),object_pairs_hook=obj,parse_constant=lambda v:(_ for _ in ()).throw(ValueError(v)))
def vec(v): return [str(x) for x in v]
def dot(a,b):
    check(len(a)==len(b),"Bad dimensions")
    return sum(x*y for x,y in zip(a,b))
def medal(arr):
    arr=sorted(arr);return arr[(len(arr)-1)//2]
def contains(r,y,x): return r[0]<=y<r[1] and r[2]<=x<r[3]
def format_model(key,phys,v,rows,observed,radii,constraints,limits,pos,primal=False):
    m={"kind":"lifted-linear-v1","domain":key,"physical":phys,"epsilon":"0","error_set":"box",
       "v":vec(v),"A":[vec(t) for t in rows],"d":vec(observed),"radii":vec(radii),
       "B":[vec(t) for t in constraints],"g":vec(limits),"nonnegative":pos}
    if primal:m["primal_exact"]=True
    return m

def pair(key):
    name=OUT/"certificates"/key
    mp=Path(str(name)+".model.json");cp=Path(str(name)+".certificate.json")
    model,cert=strict(mp),strict(cp)
    check(cert["schema"]=="StarcreamCertificate/v1" and cert["model_sha256"]==sha(mp),"Hash or schema mismatch")
    check(key==model["domain"],"Domain mismatch")
    return model,cert

def algebra(model,cert):
    def parse(z):
        check(type(z) is str and re.fullmatch(r"0|-?[1-9][0-9]{0,1023}",z),"Invalid integer")
        return int(z)
    def v(vals):return list(map(parse,vals))
    a=list(map(v,model["A"]));b=list(map(v,model["B"]));f=v(model["v"]);g=v(model["g"])
    d=v(model["d"]);r=v(model["radii"]);pos=model["nonnegative"]
    check(all(z>=0 for z in r),"Negative measurement radius")
    if cert["kind"]=="feasible":
        x=v(cert["x"]);k=parse(cert["x_denominator"])
        check(k==1 and model["primal_exact"],"Expected integer feasible witness")
        check(all(t>=0 for t,s in zip(x,pos) if s),"Negative emitted flux")
        check(all(dot(row,x)<=limit for row,limit in zip(b,g)),"Physical constraint failed")
        check(all(abs(dot(row,x)-data)<=rad for row,data,rad in zip(a,d,r)),"Detector constraint failed")
        return max((F(abs(dot(row,x)-data),rad) for row,data,rad in zip(a,d,r) if rad),default=F(0))
    check(cert["kind"]=="lower","Invalid dual kind")
    w=v(cert["w"]);lam=v(cert["multipliers"]);num,den=v(cert["claim"])
    check(len(w)==len(d) and len(lam)==len(g) and den>0 and min(lam,default=0)>=0,"Bad dual")
    for j,target in enumerate(f):
        z=target+sum(k*row[j] for k,row in zip(lam,b))-sum(k*row[j] for k,row in zip(w,a))
        check(z>=0 if pos[j] else z==0,"Exact cone test failed")
    margin=dot(w,d)-dot(lam,g)-dot(list(map(abs,w)),r)
    check(margin*den==num,"Claim differs from exact released margin")
    return F(num,den)

def hst_band(band):
    inst,center,target=HST[band]
    p=ROOT/"experiments/frontier_scout/jackpot_hst_cutouts"/("hst_cutout_skycell-p1537x06y11-ra146d7361-decn10d1146_"+inst+"_"+band.lower()+".fits")
    hd=read(p);ph=hd[0][0];sh,shape,raw=hd[1];wh,ws,wht=hd[2]
    check(shape==ws==(150,150) and sh["EXTNAME"]=="SCI" and wh["EXTNAME"]=="WHT","Invalid image planes")
    check(all(v=="square" for k,v in ph.items() if re.fullmatch(r"D[0-9]{3}KERN",k)) and ph["D001KERN"]=="square","Signed drizzle kernel")
    check(ph["FILTER"]==band and sh["BUNIT"]=="ELECTRONS/S" and all(t>0 for t in wht) and all(map(math.isfinite,raw)),"Invalid HST data")
    check(sh["CTYPE1"]=="RA---TAN" and sh["CTYPE2"]=="DEC--TAN" and F(sh["CRPIX1"])==99155 and F(sh["CRPIX2"])==-10408,"Unexpected common grid")
    check(abs(F(sh["CD1_1"])*3600+F(1,25))<F(1,10**12) and abs(F(sh["CD2_2"])*3600-F(1,25))<F(1,10**12),"Wrong sampling")
    fc=F(sh["PHOTFLAM"])*F(sh["PHOTPLAM"])**2*10**29/F(2997924580000000000)
    rates=[round(i*Q) for i in raw];cx,cy=center
    def circle(c):
        return [(y,x) for y in range(c[1]-8,c[1]+9) for x in range(c[0]-8,c[0]+9) if 4*((x-c[0])**2+(y-c[1])**2)<=289]
    ap=circle(target);n=len(ap)
    data=sum(rates[y*150+x] for y,x in ap)
    edge=sorted(rates[y*150+x] for y in range(150) for x in range(150) if 65**2<=(x-cx)**2+(y-cy)**2<=75**2)
    shot=F(max(rates[y*150+x] for y,x in ap)*Q,1)/F(ph["EXPTIME"])
    shotceil=math.isqrt(shot.numerator//shot.denominator)
    if shotceil**2<shot:shotceil+=1
    sig=max((edge[(len(edge)-1)*84//100]-edge[(len(edge)-1)*16//100]+1)//2,shotceil)
    err=n*(6*sig+1)
    hold=[]
    for rr in (15,67):
        for k in range(8):
            q=[round(cx+rr*math.cos(k*math.pi/4)),round(cy+rr*math.sin(k*math.pi/4))]
            if all(9<=i<=140 for i in q):hold.append(circle(q))
    desc=strict(OUT/"foreground.json")[band];check(desc["center_xy"]==center,"Unregistered host")
    host_range={}
    for name in HOSTS:
        atoms=desc["models"][name]["atoms"]
        for width,axis,pa,m,phase,amp in atoms:
            check(math.isfinite(amp) and amp>=0 and width in (0,.07,.16,.32,.60,1.05,1.8,3.2),"Invalid foreground atom")
            check((axis,pa) in ((1.,0.),(.68,-30.),(.84,35.),(.98,0.)),"Invalid foreground ellipse")
            check(m in {"circular":(0,),"elliptical":(0,),"m34":(0,3,4),"m134":(0,1,3,4)}[name],"Invalid harmonic")
            if name=="circular":check(axis==1.,"Noncircular atom")
            if m:check(axis==.84 and phase in (0,90,180,270),"Invalid harmonic phase")
        def prediction(y,x):
            dx=(x-cx)/25;dy=(y-cy)/25;theta=math.atan2(dy,dx);z=0.
            for width,q,pa,m,phase,amp in atoms:
                if width==0:z+=amp;continue
                ang=math.radians(pa);u=dx*math.cos(ang)+dy*math.sin(ang);v=dy*math.cos(ang)-dx*math.sin(ang)
                g=math.exp(-.5*(u*u+(v/q)**2)/width**2)
                if m:g*=1+.35*math.cos(m*theta-math.radians(phase))
                z+=g*amp
            return round(Q*z)
        pred=sum(prediction(y,x) for y,x in ap)
        deviation=max(abs(sum(rates[y*150+x]-prediction(y,x) for y,x in region)) for region in hold)
        host_range[name]=(pred-deviation,pred+deviation)
    tested={}
    for group in ("free","host_union",*HOSTS):
        floor=-n*sig; ceiling=None
        if group=="host_union":
            floor=max(floor,min(t[0] for t in host_range.values()));ceiling=max(t[1] for t in host_range.values())
        elif group in HOSTS:
            low,ceiling=host_range[group];floor=max(floor,low)
        sides={"free":["lower","upper"],"host_union":["lower","upper","excess_lower","dark_feasible","red_feasible"]}.get(group,["upper"])
        for side in sides:
            key=f"jackpot_{band}_{group}_{side}";m,c=pair(key)
            phys=dict(experiment="hst",band=band,foreground=group,side=side,sha256=sha(p),center_xy=center,target_xy=target,
                      radius_half_pixels=17,micro_per_rate=Q,rate_to_uJy=vec([fc.numerator,fc.denominator]))
            v=[1,0,0] if side!="upper" else [-1,0,0]
            if side=="excess_lower":v=[1,1,0]
            b=[] if ceiling is None else [[0,0,1]];g=[] if ceiling is None else [ceiling-floor]
            if side=="red_feasible":
                test=round(F({"F336W":182,"F438W":267,"F814W":676,"F160W":1786}[band]*Q,1000)/fc)
                b.extend([[1,0,0],[-1,0,0]]);g.extend([test,-test])
            elif side=="dark_feasible":b.append([1,0,0]);g.append(0)
            primal=side.endswith("_feasible")
            expected=format_model(key,phys,v,[[1,1,1]],[data-floor],[err-2*n if primal else err],b,g,[True]*3,primal)
            check(m==expected,"HST raw model mismatch "+key);tested[key]=str(algebra(m,c))
    return tested

def aperture_plan(lens,band,foot,n):
    p=ROOT/"datasets/cowls/M25"/lens
    data=json.loads((p/"positions.json").read_text(),parse_float=F)
    pts=data if isinstance(data,list) else data["arguments"]["values"]["array"]
    pairs=list(itertools.combinations(pts,2))
    selected=max(pairs,key=lambda k:sum((u-v)**2 for u,v in zip(*k)))
    scale=F(3 if band=="F150W" else 6,100); cell=F(15,1000);m=n//2
    rad=min(12,max(abs(u-v) for u,v in zip(*selected))//(3*cell))
    result=(p/band/"result/sie_model.results").read_text().rsplit("instances",1)[-1]
    delta=[]
    for i in (0,1):
        match=re.search(r"grid_offset_"+str(i)+r"\s+(\S+)",result);delta.append(F(match[1]) if match else F(0))
    rect=[tuple(foot)];aps=[]
    for pp in selected:
        center=[round(v/cell) for v in pp]
        intervals={"whole":[],"touch":[]}
        for k,s in zip(center,delta):
            left=(k-rad)*cell;right=(k+rad)*cell
            # Permit every displacement on the interval joining zero and the fitted shift.
            for typ in intervals:
                indices=[]
                for j in range(n):
                    low=(j-m-F(1,2))*scale-max(s,0);high=(j-m+F(1,2))*scale-min(s,0)
                    if (left<=low and high<=right) if typ=="whole" else (high>left and low<right):indices.append(j)
                intervals[typ].extend([min(indices),max(indices)+1])
        aps.append(intervals)
        y,x=[round((v*cell+s/2)/scale) for v,s in zip(center,delta)]
        for a,b in ((y,x),(-y,-x)):
            for h in (65,105,145,190,240,310):
                w=round(F(h,1000)/scale);rect.append((m+a-w,m+a+w+1,m+b-w,m+b+w+1))
    rect += [(m-h,m+h+1,m-h,m+h+1) for h in (2,5,9,15)]
    return list(dict.fromkeys(rect)),aps

def prefix_table(values,n):
    table=[[0]*(n+1)]
    for y in range(n):
        last=table[-1];acc=0;row=[0]
        for x in range(n):
            acc+=values[y*n+x];row.append(acc+last[x+1])
        table.append(row)
    return table

class Field:
    def __init__(self,lens,band):
        self.lens=lens;self.band=band
        folder=ROOT/"datasets/cowls/M25"/lens/band
        names=("data.fits","noise_map.fits","mask_extra_galaxies.fits","psf_71x71.fits","psf.fits","result/sie_model.results")
        self.hashes={f:sha(folder/f) for f in names};self.hashes["positions.json"]=sha(folder.parent/"positions.json")
        inputs=[read(folder/name)[0] for name in names[:4]]
        n=inputs[0][1][0];self.n=n
        check(all(z[1]==(n,n) for z in inputs[:3]),"Discovery image shape mismatch")
        factor=3 if band=="F150W" else 6
        check(F(read(folder/"psf.fits")[0][0]["PIXSCALE"])==F(factor,100),"Invalid native sampling")
        raw,noise,mask,kernel=[t[2] for t in inputs]
        coverage=[math.isfinite(v) and math.isfinite(e) and v!=-99 and e>0 for v,e in zip(raw,noise)]
        ys,xs=zip(*(divmod(i,n) for i,flag in enumerate(coverage) if flag))
        self.foot=(min(ys),max(ys)+1,min(xs),max(xs)+1);fy,hy,fx,hx=self.foot
        check((hy-fy)*(hx-fx)==sum(coverage),"Coverage has holes")
        self.rect,self.ap=aperture_plan(lens,band,self.foot,n)
        self.mask=mask
        data=[round(v*Q) for v in raw];mid=n//2
        outer=[flag and m==0 and 400**2<=((i//n-mid)**2+(i%n-mid)**2)*factor**2<=570**2 for i,(flag,m) in enumerate(zip(coverage,mask))]
        stamps=[]
        for y in range(2,n-2,5):
            for x in range(2,n-2,5):
                pix=[j*n+k for j in range(y-2,y+3) for k in range(x-2,x+3)]
                if all(outer[i] for i in pix):stamps.append(sum(data[i] for i in pix)//25)
        check(len(stamps)>=150,"Insufficient sky sample")
        self.sky=medal(stamps);self.rho=math.ceil(F(44478,10000)*medal(abs(t-self.sky) for t in stamps))+2
        edge=[d for d,o in zip(data,outer) if o];med=medal(edge)
        sig=math.ceil(F(14826,10000)*medal(abs(x-med) for x in edge))+2
        ns=[max(sig,math.floor(v*Q)+2) for v in noise]
        self.counts=data;self.sigmas=ns;self.coverage=coverage
        self.rows=[]
        for y0,y1,x0,x1 in self.rect:
            check(fy<=y0<y1<=hy and fx<=x0<x1<=hx,"Rectangle outside exposure")
            count=(y1-y0)*(x1-x0)
            val=sum(sum(data[y*n+x0:y*n+x1]) for y in range(y0,y1))
            var=sum(sum(t*t for t in ns[y*n+x0:y*n+x1]) for y in range(y0,y1))
            rad=(27*(math.isqrt(var)+1)+1)//2+count
            self.rows.append((count,val-self.sky*count,rad))
        side=math.isqrt(len(kernel));check(side*side==len(kernel) and side%2,"Invalid native kernel")
        self.side=side
        ratios=[float(t).as_integer_ratio() for t in kernel];den=max(d for _,d in ratios)
        taps=[v*(den//d) for v,d in ratios]
        self.taps=taps
        positive=[max(v,0) for v in taps];pt=sum(positive);total=sum(taps)
        check(pt>total>0,"Expected a normalized signed PSF family")
        coarse=[v*PQ//pt for v in positive];self.mass=sum(coarse)
        self.tv=math.ceil(F((pt-total)*self.mass,total))+PQ-self.mass+2
        self.prefix=prefix_table(coarse,side)
        self.primal_k={k:(prefix_table(s,side),sum(s)) for k,s in [("signed",taps),("optical",positive)]}
        self.host_radius=10 if band=="F150W" else 5
        core=[raw[y*n+x] for y in range(mid-1,mid+2) for x in range(mid-1,mid+2)]
        self.host_peak=max(1,(round(medal(core)*Q)-self.sky)//8)
        # The reference exposure sum must retain some signal from every supported cell.
        glob=self.projection([1]+[0]*(len(self.rect)-1),lower=True)
        self.floor=min(glob[y*n+x] for y in range(fy,hy) for x in range(fx,hx))
        check(self.floor>0,"Field allows a positive invisible mode")

    def indices(self,a,b,k):
        n=self.side;h=n//2
        return min(n,max(0,a-k+h)),min(n,max(0,b-k+h))

    def projection(self,weights,lower=False):
        n=self.n;side=self.side;h=side//2
        out=[0]*(n*n);fy,hy,fx,hx=self.foot;P=self.prefix
        for amp,(y0,y1,x0,x1) in zip(weights,self.rect):
            if not amp:continue
            start=max(fx,x0-h);end=min(hx,x1+h)
            xc=[self.indices(x0,x1,x) for x in range(start,end)]
            adjustment=(-1 if lower else 1)*abs(amp)*self.tv
            for y in range(max(fy,y0-h),min(hy,y1+h)):
                i,j=self.indices(y0,y1,y);up,down=P[i],P[j];idx=y*n+start
                for l,r in xc:
                    value=down[r]-down[l]-up[r]+up[l]
                    out[idx]+=amp*value+(adjustment if 0<(j-i)*(r-l)<side**2 else 0);idx+=1
        return out

    def dual(self,side):
        key=f"{self.lens}_{self.band}_{side}";m,c=pair(key)
        ph=m["physical"];weights=ph["weights"]
        check(len(weights)==len(self.rect) and all(type(x) is int and abs(x)<10**8 for x in weights),"Bad detector weights")
        phys=dict(experiment="m25_dual",lens=self.lens,band=self.band,side=side,raw_sha256=self.hashes,native_flux_scale=Q*D,weights=weights)
        sign=1 if side.endswith("lower") else -1
        if any(weights):
            g=self.projection(weights);fy,hy,fx,hx=self.foot;n=self.n;mid=n//2
            ap=(self.ap[0] if side[0]=="A" else self.ap[1])
            for y in range(fy,hy):
                for x in range(fx,hx):
                    k=y*n+x
                    if side=="field_upper":t=-1
                    elif sign==1:t=int(contains(ap["whole"],y,x) and self.mask[k]==0)
                    else:t=-int(contains(ap["touch"],y,x))
                    check(g[k]<=D*self.mass*t,"Source adjoint exceeds target "+key)
                    ry=2*mid-y;rx=2*mid-x
                    if side!="field_upper" and contains(self.foot,ry,rx):
                        check(g[k]+g[ry*n+rx]<=0,"Foreground adjoint is positive "+key)
        else:check(sign>0,"An upper bound needs detector weights")
        data=sum(w*s[1] for w,s in zip(weights,self.rows))
        error=sum(abs(w)*s[2] for w,s in zip(weights,self.rows))+self.rho*abs(sum(w*s[0] for w,s in zip(weights,self.rows)))
        truth=format_model(key,phys,[sign,0],[[sign,-1]],[data],[error],[],[],[True,True])
        check(truth==m,"JWST raw projection mismatch "+key);claim=algebra(m,c)
        if sign<0:check(claim<0,"Invalid flux ceiling")
        return key,str(claim)

    def primal(self,kind):
        key=f"{self.lens}_{self.band}_equal_{kind}";m,c=pair(key);ph=m["physical"]
        coords=ph["point_yx"];ratio=ph["ratio"];p,q=ratio
        check(type(p) is int and type(q) is int and min(p,q)>0,"Invalid ratio")
        check(len(set(map(tuple,coords)))==len(coords),"Duplicate source pixel")
        n=self.n;mid=n//2;categories=[]
        for y,x in coords:
            check(contains(self.foot,y,x) and self.mask[y*n+x]==0,"Invalid source support")
            g=0
            for i,ap in enumerate(self.ap,1):
                if contains(ap["whole"],y,x):g=i
                elif contains(ap["touch"],y,x):raise ValueError("Feasible point straddles an aperture")
            categories.append(g)
        pf,norm=self.primal_k[kind];R=self.host_radius
        host=[]
        for y in range(-R+1,R):
            for x in range(-R+1,R):
                u=R**2-y*y-x*x
                if u>0:host.append((mid+y,mid+x,(self.host_peak*u*u+R**4//2)//R**4))
        A=[];obs=[];rad=[]
        for rect,(count,d,r) in zip(self.rect,self.rows):
            def entry(y,x):
                i,j=self.indices(*rect[:2],y);l,k=self.indices(*rect[2:],x)
                return pf[j][k]+pf[i][l]-pf[j][l]-pf[i][k]
            A.append([entry(y,x) for y,x in coords]+[norm*count])
            obs.append(norm*d-sum(v*entry(y,x) for y,x,v in host));rad.append(norm*(r-2*count))
        plus=[0]*len(coords)+[1];rat=[{0:0,1:q,2:-p}[i] for i in categories]+[0]
        B=[plus,[-v for v in plus],rat,[-v for v in rat],[-int(g==2) for g in categories]+[0]]
        G=[self.rho,self.rho,0,0,-Q//10]
        phys=dict(experiment="m25_equal",lens=self.lens,band=self.band,psf=kind,raw_sha256=self.hashes,point_yx=coords,
                  ratio=ratio,host_peak_micro=self.host_peak,host_radius_pix=R,native_flux_scale=Q)
        truth=format_model(key,phys,[0]*len(plus),A,obs,rad,B,G,[True]*len(coords)+[False],True)
        check(m==truth,"JWST raw primal mismatch "+key)
        f=algebra(m,c)
        return key,str(f),tuple(ratio)

def main():
    rows={};minima={};ratios={};dense_checks={}
    from dense_admission import scores as dense_scores
    for b in HST:rows.update(hst_band(b))
    for lens in LENSES:
        for band in BANDS:
            field=Field(lens,band);minima[lens+"_"+band]=str(F(field.floor,field.mass))
            for side in ("field_upper","A_lower","A_upper","B_lower","B_upper"):
                key,val=field.dual(side);rows[key]=val
            for kind in ("signed","optical"):
                key,val,r=field.primal(kind);rows[key]=val
                if (lens,kind) in ratios:check(ratios[lens,kind]==r,"Colour differs between bands")
                ratios[lens,kind]=r
            if lens in ("COSJ095920+015851","COSJ100018+022138","COSJ100025+015245","COSJ100119+014849"):
                for kind in ("signed","optical"):
                    m,_=pair(f"{lens}_{band}_pixels_{kind}")
                    key,val,r,detail=dense_scores(field,kind,m["physical"])
                    rows[key]=val;dense_checks[key]=detail
                    if (lens,"pixels_"+kind) in ratios:check(ratios[lens,"pixels_"+kind]==r,"Dense colour mismatch")
                    ratios[lens,"pixels_"+kind]=r
    manifest=strict(OUT/"manifest.json")["certificates"]
    check(len(manifest)==len(rows) and {z["id"] for z in manifest}==set(rows),"Incomplete release")
    for z in manifest:
        check(z["model"]=="certificates/"+z["id"]+".model.json" and z["certificate"]=="certificates/"+z["id"]+".certificate.json","Wrong proof path")
    (OUT/"admission.json").write_text(json.dumps(dict(verified=len(rows),exact_claim_or_feasible_error_fraction=rows,
                minimum_robust_retention=minima,full_pixel_fits=dense_checks,equal_colour={a+"_"+b:list(v) for (a,b),v in ratios.items()}),indent=2)+"\n")
    print(len(rows),"physical admissions passed")
if __name__=="__main__":main()
