"""Find active sets. The standard-library admission code checks their exact domains."""
import hashlib
import json
import math
from fractions import Fraction as F
import numpy as np
from scipy.optimize import lsq_linear
import admit_response as v


def store(name,obj):
    (v.HERE/name).write_text(json.dumps(obj,indent=2)+"\n")


def interval_list(branch):
    _,cols,rs = v.ingest()
    cols = np.array(cols,dtype=float).T/v.UNIT
    r = np.array(rs[v.FLOORS.index(branch)],dtype=float)/v.UNIT
    idx = v.FREE+v.SHAPES
    todo = [(v.LO,v.HI)]
    pieces = {}
    while todo:
        low,high = todo.pop()
        tau = (low+high)/2
        target = -(r+float(v.time_coord(tau))*cols[:,v.TAU])
        x = lsq_linear(cols[:,idx],target,bounds=([-np.inf]*len(v.FREE)+[0.]*len(v.SHAPES),np.inf),
                       method="bvls",tol=1.e-12).x
        active = tuple(i for i,z in zip(idx,x) if i in v.SHAPES and z>1.e-9)
        a,b,cf,_ = v.piece(branch,active)
        v.require(a<=tau<=b and b>a,"Numerical search selected an invalid interval.")
        pieces[a] = {"interval":[str(a),str(b)],"active":active,"coefficients":list(map(str,cf))}
        if low<a:
            todo.append((low,a))
        if high>b:
            todo.append((b,high))
    return [pieces[k] for k in sorted(pieces)]


def crossing_brackets(curve,b,ref,level):
    edges = sorted({v.LO,v.HI,*[q for br in (b,ref) for a,h,*_ in curve[br] for q in (a,h)]})
    roots=[]
    for lo,hi in zip(edges,edges[1:]):
        tau = (lo+hi)/2
        cb,cr = (v.at(curve,br,tau)[0] for br in (b,ref))
        cf=[x-y for x,y in zip(cb,cr)]
        cf[0]-=level
        pts=[lo,hi]
        if cf[2]!=0:
            vertex = v.physical_tau(-cf[1]/(2*cf[2]))
            if lo<vertex<hi:
                pts.insert(1,vertex)
        for a,h in zip(pts,pts[1:]):
            fa,fh = v.value(cf,a),v.value(cf,h)
            if fa*fh>0:
                continue
            while h-a>F(1,10**9):
                m=(a+h)/2
                if v.value(cf,m)*fa<=0:
                    h=m
                else:
                    a=m
            roots.append([math.floor(a*10**8)/10**8,math.ceil(h*10**8)/10**8])
    return roots


def main():
    rows={b:interval_list(b) for b in v.FLOORS}
    store("affine_curve.json",rows)
    curves=v.verified_curve()
    model=v.projected_model()
    raw=(json.dumps(model,separators=(",",":"))+"\n").encode()
    (v.HERE/"response_model.json").write_bytes(raw)
    bound=F(int(model["d"][0])**2,int(model["C"][0][0]))
    claim=F(math.floor(bound*10**8),10**8)
    cert={"schema":"StarcreamCertificate/v1","kind":"distance","model_sha256":hashlib.sha256(raw).hexdigest(),
          "w":["1"],"multipliers":["1"],"claim":[str(claim.numerator),str(claim.denominator)]}
    store("response_certificate.json",cert)
    v.admit(model)
    tau=F(".06")
    q={b:v.value(v.at(curves,b,tau)[0],tau) for b in v.FLOORS}
    results={"range":[float(v.LO),float(v.HI)],"active_sets":{b:len(rows[b]) for b in rows},
             "chi2_at_tau_060":{b:float(val) for b,val in q.items()},
             "IO_minus_zero_lower_at_060":str(F(math.floor((claim-q["zero"])*10**8),10**8)),
             "crossings":{b:{str(n):crossing_brackets(curves,b,"zero",n) for n in (1,4)} for b in ("NO","IO")}}
    store("affine_results.json",results)
    print(results)


if __name__=="__main__":
    main()

