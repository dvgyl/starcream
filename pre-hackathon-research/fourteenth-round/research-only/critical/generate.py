"""Search for compact-only comparisons at a common upper pressure coefficient."""
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from time import monotonic
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions.")

HERE=Path(__file__).resolve().parent
spec=spec_from_file_location("search",HERE/"build_limits.py")
search=module_from_spec(spec)
spec.loader.exec_module(search)
u=search.u
b=u.b
S=b.S

def save(name,doc):
    (HERE/name).write_text(json.dumps(doc,sort_keys=True,separators=(",",":"))+"\n")

def recover(common,lower,first):
    old=json.loads(common.read_text())
    case=b.Cover(first,lower)
    out=[]
    def run(a,c,rows):
        def mass_cover(L,U,depth):
            k,result,gap=case.test(a,c,L,U,25)
            if k is not None:
                return [[str(L),None if U is None else str(U),k,result,str(gap)]]
            if depth>=9 or (U is not None and U-L<=Q(1,512)):
                return None
            cut=L+Q(1,8) if U is None else (L+U)/2
            left=mass_cover(L,cut,depth+1)
            if left is None:
                return None
            right=mass_cover(cut,U,depth+1)
            return None if right is None else left+right
        res=[]
        for x,y,_,_,_ in rows:
            L=max(case.mass,Q(x))
            U=Q(y) if y is not None else None
            if U is not None and U<=L:
                continue
            covered=mass_cover(L,U,0)
            if covered is None:
                if c-a<S//100000:
                    raise ArithmeticError(("bridge",a/S,c/S,L,U))
                m=(a+c)//2
                run(a,m,rows)
                run(m,c,rows)
                return
            res+=covered
        out.append([str(a),str(c),res])
    for a,c,rows in old["cover"]:
        run(int(a),int(c),rows)
    doc=dict(mass=lower,first=first,scale=str(S),mass_cells=b.CELLS,cover=out,
             checker_sha256=b.digest(HERE/"bridge.py"),common_sha256=b.BASE_HASH,files=b.base.FILES)
    print("bridge",b.verify(doc),flush=True)
    return doc

def retarget(item,params):
    case=u.Case(**params)
    began=monotonic()
    found=[]
    count=0
    def run(a,c,l,h,config,depth):
        nonlocal count
        count+=1
        k,gap,frac=case.check(a,c,l,h,config,32)
        if k is not None:
            found.append([str(a),str(c),str(l),None if h is None else str(h),config,k,str(gap),str(frac)])
            if len(found)%250==0:
                print("reused",len(found),count,"seconds",round(monotonic()-began,2),flush=True)
            return
        if depth==0:
            run(a,c,l,h,(config[0]+16,config[1]+24,config[2]+1),depth+1)
            return
        if depth>14:
            raise ArithmeticError((a/S,c/S,l,h,config,gap/S))
        if h is None and l==0 and c-a<=S//350:
            run(a,c,l,Q(8),config,depth+1)
            run(a,c,Q(8),h,config,depth+1)
        elif h is not None and (h-l)*S>2800*(c-a):
            m=(l+h)/2
            run(a,c,l,m,config,depth+1)
            run(a,c,m,h,config,depth+1)
        else:
            m=(a+c)//2
            cfg=search.mesh(m-a)
            run(a,m,l,h,cfg,depth+1)
            run(m,c,l,h,cfg,depth+1)
    for a,c,l,h,config,*_ in item["rectangles"]:
        run(int(a),int(c),Q(l),None if h is None else Q(h),config,0)
    u.verify_partition([(int(a),int(c),Q(l),None if h is None else Q(h)) for a,c,l,h,*_ in found])
    print("success",params,len(found),count,round(monotonic()-began,2),flush=True)
    return dict(parameters=params,pressure_left=str(case.pA),pressure_right=str(case.pB),
                energy_floor=str(case.E),rectangles=found)

def main():
    u.load(Path(sys.argv[1]))
    reference=Path(sys.argv[2])
    for task in sys.argv[3:]:
        if task in ("bridge","endpoint_bridge"):
            cases=[("1.9995","1.65")] if task=="bridge" else [("1.94","1.6"),("1.9497","1.65")]
            for low,first in cases:
                try:
                    doc=recover(reference/"bridge.json",low,first)
                except ArithmeticError as failure:
                    print(failure,flush=True)
                else:
                    save(task+".json",doc)
                    break
            assert (HERE/(task+".json")).exists()
            continue
        name,t,m,q,seed=task.split(",")
        params=dict(t=t,end="2",mass=m,cap=q)
        print("begin",name,params,flush=True)
        try:
            if seed=="-":
                item=search.build(params)
            else:
                original=json.loads((reference/(seed+".json")).read_bytes())
                item=retarget(original["families"][0]["ranges"][0],params)
            bridge=HERE/("bridge.json" if Q(m)>=Q("1.9995") else "endpoint_bridge.json")
            doc=search.record(item,bridge)
            save(name+".json",doc)
        except ArithmeticError as failure:
            print(name,"unresolved",failure,flush=True)
        u.Case.layers.cache_clear()
        u.Case.knots.cache_clear()
if __name__=="__main__":
    main()
