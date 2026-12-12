"""Rebuild the ordering-gap proof with Python's standard library."""
import argparse
import ast
import hashlib
import json
import math
import struct
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from zipfile import ZipFile

HERE=Path(__file__).resolve().parent
DATA=HERE.parents[1]/"datasets"/"cosmology"
UNIT=10**7
NODES=(0.,.004,.012,.026,.05,.085,.14,.24,.45,.8)
INTERP=(0,3,5,7,9)
RAW={
    "mean.txt":"9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
    "cov.txt":"252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
    "plik.npz":"86dea2d35eaf39a39e807cd63ec853a6f59d58b5e2ac2645e08b94ca8d487b49",
    "lens_response.npz":"6900f6fa26a1413e5145b11d6becc49eab43d7357b10fa33e289715a2e3fed01",
    "pantheon_plus.dat":"1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8",
    "pantheon_plus_cov.txt":"abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc",
    "des_dovekie_hd.csv":"2f57019d783eaa976df80a41b0054171a2d994ee9808d715ce850c2df5720aaf",
    "des_dovekie_cov.npz":"ffd3124b32148b1372bd95fda9299269f0352a9f8eee02d416c610e38495463b",
    "des_dovekie_lik.py":"78526c0e6013619e3586a5509be504f0bc5f0461d1e55a3d5bec0154353645ff",
    "union3p1.fits":"bfebb15f64f2c39eb33fca91a6b370cfaebbe8946fcdd58c8d1019ea302482b9",
}
SLICES={"Pantheon+":(648,721),"Dovekie":(721,794),"Union3.1":(794,816)}
GENERATORS={
    "physics.py":"78f65376d22775f9780a0ca56f51ace6bf6592f7d264a396518a57fd279c8e4c",
    "observations.py":"0269f54fd6edbcd668604181f8d3025917674e0e370f386445f6959ca03f6fe0",
    "sample.py":"6baefc9bdc4ab2042094cc689eec14b15baa0571d047daf28c164495fe577b88",
}


def require(ok,message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def check_raw():
    for n,d in RAW.items():
        require(sha(DATA/n)==d, f"Raw input digest mismatch for {n}.")


def array(arc,name):
    with arc.open(name+".npy") as f:
        require(f.read(8)==b"\x93NUMPY\x01\x00","Unsupported NumPy record.")
        length=struct.unpack("<H",f.read(2))[0]
        head=ast.literal_eval(f.read(length).decode("latin1").strip())
        raw=f.read()
        if name=="residual":
            require(head["descr"]=="<f8" and head["shape"]==(816,),"Invalid residual array.")
            return struct.unpack("<816d",raw)
        require(head["shape"]==() and head["descr"].startswith("<U"),"Invalid metadata array.")
        return json.loads(raw.decode("utf-32-le"))


def expected(b,m):
    squared={"NO":(0,.0000749,.002513),"IO":(.002484-.0000749,.002484,0)}
    return [math.sqrt(m*m+y) for y in squared[b]]


@lru_cache(maxsize=256)
def sample(file,digest):
    p=HERE/"samples"/file
    require(p.parent==HERE/"samples" and sha(p)==digest,"Sample digest mismatch.")
    with ZipFile(p) as arc:
        return array(arc,"residual"),array(arc,"args"),array(arc,"meta")


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def source_data(spec):
    require(spec["raw_sha256"]==RAW,"The proof has different raw observations.")
    require(spec["generator_sha256"]==GENERATORS,"The proof has different sky generators.")
    for name,digest in GENERATORS.items():
        require(sha(HERE/name)==digest,f"The sky generator {name} has changed.")
    fam,sn=spec["family"],spec["catalog"]
    require(fam in ("canonical","nonphantom","crossing","LCDM") and sn in SLICES,"Unknown model.")
    n={"LCDM":8,"canonical":11,"nonphantom":10,"crossing":10}[fam]
    x=spec["reference"]
    require(len(x)==n and abs(.055+.007*x[5]-.05)<1.e-10,"Wrong response center.")
    def get(label,b,m,ref=None):
        file,digest=spec["files"][label]
        vec,pars,meta=sample(file,digest)
        require(pars["family"]==fam and pars["branch"]==b and pars["m0"]==m,"Wrong branch or mass.")
        require(not pars["degenerate"] and pars["boost"]==1.,"Wrong physical spectrum.")
        if ref is not None:
            require(pars["x"]==ref,"Wrong parameter point.")
        coords=pars["x"]
        require(abs(meta["N_eff"]-3.044)<1.e-10 and meta["H0"]>0 and meta["rdrag_Mpc"]>0,
                "The stored radiation density or distance scale is invalid.")
        require(abs(meta["tau"]-(.055+.007*coords[5]))<1.e-12 and
                abs(meta["Alens"]-(1+.1*coords[7]))<1.e-12,"The sky has a different depth or lensing amplitude.")
        if fam=="canonical":
            require(all(0<=a<=2 for a in coords[8:]),"The canonical amplitudes are outside their physical bounds.")
        if fam=="nonphantom":
            require(all(a>=0 for a in coords[8:]),"The CPL endpoints violate the non-phantom bound.")
        exp=expected(b,m)
        require(all(abs(v-w)<1.e-12 for v,w in zip(meta["masses_eV"],exp,strict=True)),"Invalid masses.")
        require(all(abs(v-w)<4.e-8 for v,w in zip(meta["recovered_massive_eV"],[q for q in exp if q>0],strict=True)),
                "CAMB mass mismatch.")
        a,h=SLICES[sn]
        return [F(v) for v in vec[:648]+vec[a:h]],pars["x"]
    baseline,_=get("local_NO_0","NO",0.,x)
    cols=[]
    for i in range(n):
        v,dx=get(f"j{i}","NO",0.)
        require(all(y==z for k,(y,z) in enumerate(zip(dx,x,strict=True)) if k!=i),"Mixed stencil coordinates.")
        step=F(dx[i])-F(x[i])
        require(0<abs(step)<1,"Invalid finite difference.")
        cols.append([round(UNIT*(a-b)/step) for a,b in zip(v,baseline,strict=True)])
    nodes={}
    for b in ("NO","IO"):
        originals=[get(f"central_{b}_{i}",b,m,spec["central_reference"])[0] for i,m in enumerate(NODES)]
        shifts={i:[a-h for a,h in zip(get(f"local_{b}_{i}",b,NODES[i],x)[0],originals[i],strict=True)]
                for i in INTERP}
        mass=[sum(expected(b,m)) for m in NODES]
        vv=[]
        for k,v in enumerate(originals):
            left=max(i for i in INTERP if i<=k)
            right=min(i for i in INTERP if i>=k)
            w=F(0) if left==right else F(round(10**12*(mass[k]-mass[left])/(mass[right]-mass[left])),10**12)
            vv.append([round(UNIT*(a+(1-w)*l+w*r)) for a,l,r in zip(v,shifts[left],shifts[right],strict=True)])
        nodes[b]=vv
    return cols,nodes


def domains(spec,n):
    lo=[-18,-20,-16,-18,-18,F(-55,7),-15,-10]
    hi=[18,20,16,18,18,135,15,30]
    if spec["family"]=="canonical":
        lo+= [0]*3
        hi+= [2]*3
    elif n>8:
        lo+= [-3,-8] if spec["family"]=="crossing" else [0,0]
        hi+= [4,F(5,2)]
    x=list(map(lambda y:F(str(y)),spec["reference"]))
    limits=[(F(l)-t,F(h)-t) for l,h,t in zip(lo,hi,x,strict=True)]+[(F(0),F(1))]
    held={5:(F(spec["tau"])-F(".055"))/F(".007")-x[5]}
    require(spec["tau"]=="0.040","Unsupported certificate depth.")
    if spec["lensing"]=="fixed":
        held[7]=-x[7]
    else:
        require(spec["lensing"]=="free","Unknown lensing setting.")
    return limits,held


def normal_system(cols,nodes,k,gg):
    r=nodes[k]
    dm=[v-u for u,v in zip(r,nodes[k+1],strict=True)]
    gm=[dot(c,dm) for c in cols]
    g=[row+[gm[i]] for i,row in enumerate(gg)]+[gm+[dot(dm,dm)]]
    h=[dot(c,r) for c in cols]+[dot(dm,r)]
    return g,h,dot(r,r)


def solve(g,h):
    a=[[F(v) for v in row]+[F(y)] for row,y in zip(g,h,strict=True)]
    for i in range(len(a)):
        require(a[i][i]>0,"The normal matrix has a nonpositive pivot.")
        for j in range(i+1,len(a)):
            f=a[j][i]/a[i][i]
            for k in range(i+1,len(a)+1):
                a[j][k]-=f*a[i][k]
    x=[F(0)]*len(a)
    for i in reversed(range(len(a))):
        x[i]=(a[i][-1]-dot(a[i][i+1:-1],x[i+1:]))/a[i][i]
    return x


def certified_minimum(g,h,rr,limits,held,active):
    require(len(active)==len(limits) and set(active)<=set("FULH"),"Invalid active set.")
    fixed=dict(held)
    for i,c in enumerate(active):
        require((c=="H")==(i in held),"Incorrect fixed coordinate.")
        if c in "LU":
            fixed[i]=limits[i][c=="U"]
    free=[i for i,c in enumerate(active) if c=="F"]
    hs=[-h[i]-sum(g[i][l]*v for l,v in fixed.items()) for i in free]
    sol=solve([[g[i][j] for j in free] for i in free],hs)
    v=[F(0)]*len(active)
    for i,q in list(fixed.items())+list(zip(free,sol,strict=True)):
        v[i]=q
    grad=[h[i]+dot(row,v) for i,row in enumerate(g)]
    for i,c in enumerate(active):
        require(limits[i][0]<=v[i] and (limits[i][1] is None or v[i]<=limits[i][1]),"The fitted point violates its domain.")
        require(c=="H" or (c=="F" and grad[i]==0) or (c=="L" and grad[i]>=0) or
                (c=="U" and grad[i]<=0),"A first-order optimality inequality failed.")
    return (rr+dot(h,v)+dot(grad,v))/UNIT**2


def admitted(spec):
    cols,nodes=source_data(spec)
    gg=[[dot(a,b) for b in cols] for a in cols]
    limits,held=domains(spec,len(cols))
    mins={}
    for b,arr in nodes.items():
        pieces=spec["active"][b]
        require(len(pieces)==len(NODES)-1,"An interval is missing.")
        vals=[certified_minimum(*normal_system(cols,arr,k,gg),(limits[:-1]+[(F(0),None)] if k==len(NODES)-2 else limits),held,side)
              for k,side in enumerate(pieces)]
        mins[b]=min(vals)
    gap=mins["IO"]-mins["NO"]
    require(gap>0,"This contrast requires a positive gap.")
    return gap,mins


def kernel(specpath,spec,gap):
    # An exact rational gap P/Q has the one-dimensional squared distance P^2/(PQ).
    # The separate constrained normal-equation proof supplies its physical meaning.
    return {"kind":"lifted-linear-v1","domain":"local ordering gap | "+" | ".join(
        [spec["family"],spec["catalog"],spec["lensing"],spec["tau"]]),
        "input_sha256":sha(specpath),"scale":str(UNIT),"A":[["1"]],"B":[["1"]],
        "g":["0"],"v":["0"],"nonnegative":[False],"d":[str(gap.numerator)],
        "C":[[str(gap.numerator*gap.denominator)]],"epsilon":"0","error_set":"ellipsoid"}


def verify_bundle(specpath):
    spec=json.loads(specpath.read_text())
    gap,mins=admitted(spec)
    model=json.loads(specpath.with_suffix(".model.json").read_text())
    require(model==kernel(specpath,spec,gap),"The reduced model does not match the physical admission.")
    cert=json.loads(specpath.with_suffix(".cert.json").read_text())
    val=F(*map(int,cert["claim"]))
    require(val<=gap<val+F(1,10**7),"The certificate precision is invalid.")
    print(f"{specpath.stem}  {float(val):.7f} <= gap < {float(val)+1.e-7:.7f}")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("specs",nargs="*",type=Path)
    args=parser.parse_args()
    check_raw()
    for p in args.specs or sorted((HERE/"proofs").glob("*.source")):
        verify_bundle(p)

