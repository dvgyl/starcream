"""Search for compactness and energy rectangles. Only the saved successes enter the proof."""
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
from fractions import Fraction as Q
from time import monotonic
import json,sys
HERE=Path(__file__).resolve().parent
spec=spec_from_file_location("limits",HERE/"limits.py")
u=module_from_spec(spec)
spec.loader.exec_module(u)
S=u.S

def mesh(width):
    if width>S//300: return (52,44,5)
    if width>S//850: return (76,68,5)
    if width>S//2000:return (92,96,6)
    if width>S//4400:return (112,128,6)
    if width>S//9000:return (142,164,6)
    if width>S//17000:return (188,208,7)
    if width>S//30000:return (212,252,7)
    if width>S//55000:return (256,320,7)
    return (304,416,8)

def build(params):
    case=u.Case(**params)
    started=monotonic()
    results=[]
    count=0
    def rec(a,c,l,h):
        nonlocal count
        width=c-a
        config=mesh(width)
        if h is None and l==0:
            config=mesh(max(width,S//2000))
        elif h is not None:
            config=mesh(max(width,int((h-l)*S/4500)))
        count+=1
        k,excess,frac=case.check(a,c,l,h,config,25)
        if k is not None:
            results.append([str(a),str(c),str(l),None if h is None else str(h),config,k,str(excess),str(frac)])
            if len(results)%100==0:
                print('ok',len(results),'tries',count,'z',a/S,c/S,'g',l,h,'sec',round(monotonic()-started,2),flush=True)
            return
        if width<S//100000 and h is not None and h-l<Q('.04'):
            raise ArithmeticError(('unresolved',a/S,c/S,l,h,config,excess/S,frac/S))
        if h is None and l==0 and width<=S//350:
            rec(a,c,l,Q(8));rec(a,c,Q(8),None)
        elif h is None and l>0 and width<S//10000:
            assert l<40
            rec(a,c,l,l*2);rec(a,c,l*2,None)
        elif h is not None and (h-l)*S>2800*width:
            mid=(l+h)/2
            rec(a,c,l,mid);rec(a,c,mid,h)
        else:
            assert width>S//10**7
            mid=(a+c)//2
            rec(a,mid,l,h);rec(mid,c,l,h)
    endpoints=[u.GOAL,S//5,22*S//100,23*S//100,24*S//100,S//4,26*S//100,27*S//100,3*S//10,S//2]
    for a,c in zip(endpoints,endpoints[1:]):
        rec(a,c,Q(0),None)
    item=dict(parameters=params,pressure_left=str(case.pA),pressure_right=str(case.pB),
              energy_floor=str(case.E),rectangles=results)
    u.verify_partition([(int(a),int(c),Q(l),None if h is None else Q(h)) for a,c,l,h,*_ in results])
    print('finished',params,len(results),count,monotonic()-started,flush=True)
    return item

def record(item,bridge):
    params=item["parameters"]
    return dict(scale=str(S),checker_sha256=u.b.digest(HERE/"limits.py"),bridge_sha256=u.b.digest(bridge),
                families=[dict(start=params['t'],mass=params['mass'],cap=params['cap'],ranges=[item])])

def main():
    u.load(Path(sys.argv[1]))
    bridge=HERE/'bridge.json'
    for arg in sys.argv[2:]:
        tag,t,mass,cap=arg.split(',')
        params=dict(t=t,end='2',mass=mass,cap=cap)
        print('begin',params,flush=True)
        try:
            item=build(params)
        except ArithmeticError as exc:
            print(tag,'incomplete',exc,flush=True)
            continue
        out=record(item,bridge)
        (HERE/(tag+'.json')).write_text(json.dumps(out,sort_keys=True,separators=(',',':'))+'\n')
        u.Case.layers.cache_clear()
        u.Case.knots.cache_clear()

if __name__=='__main__':
    main()
