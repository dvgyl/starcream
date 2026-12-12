"""Write the standalone outer-family replay."""
from pathlib import Path
a=Path('outer_probe.py').read_text()
b=Path('outer_case.py').read_text()
g=Path('mass_general.py').read_text()
src='''"""Check upper mass limits with a family of outer pressure laws. Run with -IB."""
import csv
import json
import sys
from bisect import bisect_left
from fractions import Fraction as Q
from functools import cache
from importlib.util import module_from_spec, spec_from_file_location
from math import isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions.")
HERE=Path(__file__).resolve().parent
spec=spec_from_file_location("stellar_base", HERE/"check.py")
v=module_from_spec(spec)
spec.loader.exec_module(v)
S=v.S
up=v.up
dn=v.down
ceil=v.ceil

'''
src+=a[a.index('def cubetop('):a.index('def check(')]
src+=b[b.index('def hlower('):b.index('    def radial(')]
src=src.replace("def allowed(km=Q('.0058'),ec=Q('165')):\n    import csv\n    root=Path(os.environ['ROOT'])","def allowed(root,km=Q('.0058'),ec=Q('165')):")
src=src.replace("tests.append((label,len(vals),float(max(x[0] for x in vals))**(1/3),float(min(x[1] for x in vals))))",'''assert rows[-1][1] >= ec
        tests.append(dict(profile=label, segments=len(vals),
                          maximum_p_cubed_over_energy_fourth=str(max(x[0] for x in vals)),
                          minimum_quadratic_margin=str(min(x[1] for x in vals))))''')
src=src.replace("def __init__(self,t,end=None,m='2.0799995',cap='1/3',P='3.6',E='165',km='.0058',N=160,d=32,n=96,s=3,r=5,goal='.12',hcap=None):","""def __init__(self,t,end,m,goal):
        cap, P, E, km = '1/3', '3.6', '165', '.0058'
        N, d, n, s, r = 160, 32, 96, 3, 5""")
src=src.replace("self.end=self.t if end is None else Q(end)","self.end=Q(end)\n        assert Q('1.1') < self.t < self.end <= 2")
src=src.replace("        self.hcap=None if hcap is None else up(Q(hcap))\n","")
src=src.replace("self.inner=[];self.grid=[]", "self.inner=[]")
src=src.replace("            self.grid.append((up((q-p)/(e+p)),dn(q),dn(f)))\n","")
src=src[:src.index('        hs=sum(')] + '''        self.slabs=self.inner[::-1]+[row[:7] for row in edge[::-1]]
        assert self.nodes[-1] == (self.ph,self.eh)
        assert 1 < self.goal < S//2
''' + src[src.index('    def high('):]
src=src.replace("        e=max(quarter((q/km)**3),80*hlower(max(Q(0),q-Q('.01'))))\n","")
src=src.replace("minj,None,e))","minj,None))")
src+=g[g.index("def reduced_levels("):g.index("def probe(")]
src=src.replace("    return None, (y/S,w[N//2]/S,p/S),crossing/S","    return None, None, None")
src=src.replace("            den=radius*S-2*a*ml","            assert (radius-1)**3 < w[i]*S**2 <= radius**3\n            den=radius*S-2*a*ml")
src+='''

def validate_formulas():
    # These exact checks establish the secondary pressure bound for all energies.
    k=Q(".0058")
    left=Q(".015")
    right=Q(75,135)**2
    assert k**3*135**4*left <= 1
    assert left < right
    assert all(6400*(p-Q(".01")) >= (135*p)**2 for p in (left,right))
    assert 6400*(right-Q(".01")) >= 75**2*right
    assert k**3*165**4 >= Q("3.6")**3

def verify(item):
    c=Star(**item["params"])
    assert item["pressure"] == str(c.ph) and item["energy"] == str(c.eh)
    assert item["mass_cells"] == 100
    H=sum(row[3] for row in c.slabs)
    assert H == int(item["H"]) and H < S
    bridge=dn((Q(1)-Q(2,5)/(1-Q(H,16*S))**64)/2)
    assert int(item["bridge"]) == bridge >= c.goal
    cursor=0
    volumes=[]
    crossings=[]
    horizons=0
    for lo,hi,parts in item["total"]:
        a,b=int(lo),int(hi)
        assert cursor == a < b <= 3*S//10 and parts
        mass=c.L
        for row in parts:
            lower,upper,k,result,bound=row
            assert mass is not None and Q(lower) == mass and k > 0
            cutoff=None if upper is None else Q(upper)
            assert cutoff is None or cutoff > mass
            actual=mass_check(c,a,b,mass,cutoff,N=100,times=k)
            assert actual == (k,result,int(bound))
            if result=="volume":
                assert int(bound)>0
                volumes.append(int(bound))
            elif result=="bridge":
                assert cutoff is not None and int(bound)>=c.goal
                crossings.append(int(bound))
            else:
                assert result=="horizon" and int(bound)>=0
                horizons+=1
            mass=cutoff
        assert mass is None
        cursor=b
    assert cursor == 3*S//10
    cursor=c.goal
    margins=[]
    for lo,hi,k,gap,ratio in item["core"]:
        a,b=int(lo),int(hi)
        assert cursor == a < b <= S//2 and k>=0
        assert 0 < int(ratio) <= S and int(gap)>0
        assert c.high(a,b,k) == (k,int(gap),int(ratio))
        margins.append(int(gap))
        cursor=b
    assert cursor == S//2
    return dict(first=str(c.t),last=str(c.end),mass=str(c.L),H=str(H),
                total=len(item["total"]),core=len(margins),max_passes=max(r[2] for r in item["core"]),
                volume_contradictions=len(volumes),crossings=len(crossings),horizon=horizons,
                minimum_volume_excess=str(min(volumes)), minimum_core_excess=str(min(margins)),
                minimum_crossing=str(min(crossings)),analytic_bridge=str(bridge))

def main():
    if len(sys.argv) != 3:
        raise SystemExit("Use python3 -IB outer_check.py REPOSITORY RECORD.json")
    root=Path(sys.argv[1])
    v.read(root)
    doc=json.loads(Path(sys.argv[2]).read_bytes())
    assert doc["checker_sha256"]==v.digest(Path(__file__))
    assert doc["common_sha256"]==v.digest(HERE/"check.py")
    assert doc["scale"]==str(S) and doc["files"]==v.FILES
    validate_formulas()
    assert allowed(root)==doc["examples"]
    assert doc["families"]
    for family in doc["families"]:
        current=Q(family["first"])
        for item in family["ranges"]:
            params=item["params"]
            assert Q(params["t"])==current
            assert Q(params["m"])==Q(family["mass"])
            current=Q(params["end"])
            print(json.dumps(verify(item),sort_keys=True),flush=True)
        assert current==2

if __name__=="__main__":
    main()
'''
Path('outer_check.py').write_text(src)
