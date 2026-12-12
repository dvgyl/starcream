"""Search for a compactness and mass cover. Print the successful rows."""
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions.")

HERE=Path(__file__).resolve().parent
spec=spec_from_file_location("bridge",HERE/"bridge.py")
b=module_from_spec(spec)
spec.loader.exec_module(b)
S=b.S

def main():
    b.load(Path(sys.argv[1]))
    case=b.Cover("1.6","1.94")
    cover=[]
    def visit(a,c):
        def row(mass,cut):
            k,reason,val=case.test(a,c,mass,cut,16)
            if k is None:
                return None
            return [str(mass),None if cut is None else str(cut),k,reason,str(val)]
        lo=case.mass
        rows=[]
        final=row(lo,None)
        if final is None and c-a>S//100:
            middle=(a+c)//2
            visit(a,middle)
            visit(middle,c)
            return
        while final is None:
            for exponent in range(1,9):
                right=lo+Q(1,2**exponent)
                proof=row(lo,right)
                if proof is not None:
                    lo=right
                    rows.append(proof)
                    break
            else:
                assert c-a>=S//10000
                mid=(a+c)//2
                visit(a,mid)
                visit(mid,c)
                return
            final=row(lo,None)
            assert lo<10
        rows.append(final)
        cover.append([str(a),str(c),rows])
    grid=[5,10,13,15,20,25,31]
    for x,y in zip(grid,grid[1:]):
        visit(x*S//100,y*S//100)
    record=dict(mass="1.94",first="1.6",scale=str(S),mass_cells=b.CELLS,cover=cover,
                checker_sha256=b.digest(HERE/"bridge.py"),common_sha256=b.BASE_HASH,files=b.base.FILES)
    print(json.dumps(record,indent=1))

if __name__=="__main__":
    main()
