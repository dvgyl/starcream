"""Solve each aperture LP and release an exact dual and a matching primal endpoint."""
from common import *
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from math import lcm
from scipy.optimize import linprog
import admit

def equations(rows,limits,n):
    """Solve a full-rank subset in exact arithmetic."""
    pivots={}
    for row,h in zip(rows,limits):
        r=[F(int(k)) for k in row]+[F(int(h))]
        for k in sorted(pivots):
            if r[k]:
                m=r[k];r=[x-m*y for x,y in zip(r,pivots[k])]
        col=next((i for i in range(n) if r[i]),None)
        if col is None:continue
        pivot=r[col];r=[x/pivot for x in r]
        for i,old in pivots.items():
            if old[col]:
                fac=old[col];pivots[i]=[x-fac*y for x,y in zip(old,r)]
        pivots[col]=r
        if len(pivots)==n:break
    if len(pivots)!=n:raise ValueError("Active set does not define a unique vertex")
    return [pivots[i][-1] for i in range(n)]

def fractions_vector(x):
    den=lcm(*(y.denominator for y in x))
    return [str(int(y*den)) for y in x],str(den)

def solve(ctx,group,idx,side,scene=""):
    m=admit.model(ctx,group,idx,side,scene=scene)
    a,b=np.array(m["A"],int),np.array(m["B"],int)
    d,r,g,v=[np.array(m[x],int) for x in ("d","radii","g","v")]
    K=np.vstack([a,-a,b])
    H=np.r_[d+r,-d+r,g]
    fit=linprog(v,A_ub=K,b_ub=H/admit.UNIT,bounds=(0,None),method="highs-ds",
                options={"primal_feasibility_tolerance":1.e-9,"dual_feasibility_tolerance":1.e-9})
    if not fit.success:raise RuntimeError((group,idx,side,scene,fit.message))
    n=len(v);state=fit.x*admit.UNIT
    KK=np.vstack([K,-np.eye(n,dtype=int)]);HH=np.r_[H,np.zeros(n,dtype=int)]
    active=np.abs(KK@state-HH)<.001
    x=equations(KK[active],HH[active],n)
    nums,den=fractions_vector(x)
    if scene:
        cert=dict(kind="feasible",x=nums,x_denominator=den);flux=None
    else:
        lam=[F(-float(x)).limit_denominator(10**8) for x in fit.ineqlin.marginals]
        scale=lcm(*(y.denominator for y in lam));ln=[int(z*scale) for z in lam]
        m=admit.model(ctx,group,idx,side,scale)
        w=[i-j for i,j in zip(ln[len(d):2*len(d)],ln[:len(d)])]
        lm=ln[2*len(d):]
        val=sum(int(i)*j for i,j in zip(d,w))-sum(int(i)*abs(j) for i,j in zip(r,w))-sum(int(i)*j for i,j in zip(g,lm))
        assert F(val,scale)==sum(q*int(y) for q,y in zip(x,v))
        cert=dict(kind="lower",w=list(map(str,w)),multipliers=list(map(str,lm)),claim=[str(val),"1"],
                  endpoint={"x":nums,"denominator":den})
        flux=abs(F(val,scale*admit.UNIT))
    raw=json.dumps(m,ensure_ascii=True,separators=(",",":"),sort_keys=True).encode()
    cert.update(schema="StarcreamCertificate/v1",model_sha256=hashlib.sha256(raw).hexdigest())
    folder=OUT/"certificates";folder.mkdir(exist_ok=True)
    mp=folder/(m["domain"]+".model.json");cp=folder/(m["domain"]+".certificate.json")
    mp.write_bytes(raw);cp.write_text(json.dumps(cert,separators=(",",":"),sort_keys=True)+"\n")
    admit.replay_cert(m,cert,mp)
    return m["domain"],dict(model=mp.relative_to(OUT).as_posix(),certificate=cp.relative_to(OUT).as_posix(),
                            flux_uJy_rational=[str(flux.numerator),str(flux.denominator)] if flux is not None else None,
                            flux_uJy=float(flux) if flux is not None else None)

def verify_external(results):
    executable=str(Path(sys.executable).parent/"starcream")
    js=str(OUT.parents[1]/"starcream/js/verify.mjs")
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE="1",OMP_NUM_THREADS="2",OPENBLAS_NUM_THREADS="2")
    def run(cmd):
        return subprocess.run(cmd,env=env,cwd=OUT,check=True,text=True,capture_output=True).stdout
    for name,row in results.items():
        pair=[row["model"],row["certificate"]]
        py=json.loads(run([executable,"verify",*pair,"--json"]))
        node=json.loads(run(["node",js,*pair]))
        assert py["ok"] and node["ok"] and py["model_sha256"]==node["model_sha256"]
        if py["claim"] is not None:
            assert F(*map(int,py["claim"]))==F(*map(int,node["claim"]))
        suite=run([executable,"tamper-test",*pair])
        checks=[l for l in suite.splitlines() if "PASS (rejected)" in l]
        assert "FAIL" not in suite and checks
        row.update(python=py["ok"],js_bigint=node["ok"],digest=py["model_sha256"],
                   tamper_mutations_rejected=len(checks))
    return run([sys.executable,"-ISB",str(OUT/"admit.py")]).strip()

def main():
    ctx=admit.context();results={}
    for group in admit.GROUPS:
        for idx in (2,3,12,13):
            for side in ("lower","upper"):
                name,row=solve(ctx,group,idx,side)
                results[name]=row
    for case in ("dark","red0","red5"):
        name,row=solve(ctx,"coupled",2,"feasible",case);results[name]=row
    replay=verify_external(results)
    raw_mutations=[]
    with tempfile.TemporaryDirectory(dir=OUT) as temp:
        folder=Path(temp)
        for p in DATA.glob("*.fits"):(folder/p.name).symlink_to(p)
        for p in sorted(DATA.glob("*.fits")):
            altered=folder/p.name;altered.unlink()
            raw=bytearray(p.read_bytes());raw[-2881]^=1;altered.write_bytes(raw)
            try:
                admit.replay_pixels(folder)
            except ValueError as exc:
                if "Raw SHA-256 mismatch" not in str(exc):raise
                raw_mutations.append(p.name)
            else:raise ValueError("Changed exposure passed admission")
            altered.unlink();altered.symlink_to(p)
    dump("verification.json",dict(standalone=replay,certificates=results,admission=ctx,
                                   rejected_changed_raw_exposures=raw_mutations))
    print(replay, sum(v["tamper_mutations_rejected"] for v in results.values()),"rejected mutations")
    print([(name,i["flux_uJy"]) for name,i in results.items() if name.startswith("coupled") and name.endswith("upper")])
if __name__=="__main__":main()

