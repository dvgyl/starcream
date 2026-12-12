"""Generate range certificates. Run from this directory."""
import os,time
from pathlib import Path
HERE=Path.cwd()
exec(Path("tail_check.py").read_text().split('if __name__ == "__main__"')[0].replace("Path(__file__).resolve().parent","Path.cwd()"))
b.read(Path(os.environ["ROOT"]))
down=b.down
src=Path('band_check.py').read_text()
exec("class Walker(Range):\n"+src[src.index('    def cover(self,'):])
def lower(c,N):
    iv=c.inverse()
    rows=[]
    def rec(a,d):
        k,key,v=b.low(a,d,c.scales,N,iv,b.down(c.start),24)
        if k is not None:
            rows.append([str(a),str(d),k,key,str(v)])
            return
        if d-a<S//10**6:raise ValueError(('low',float(c.t),float(c.end),a/S,v/S))
        m=(a+d)//2
        rec(a,m)
        rec(m,d)
    rec(0,S//2)
    return rows
def build(tag,t,end,m='2.0799995',cap='1/3',points=64,below=False,start='.125',radial=88,sub=3,count=4,gaps=(),N=160):
    now=time.time()
    cfg=dict(t=t,end=end,mass=m,cap=cap,points=points,below=below,start=start,radial=radial,sub=sub,count=count,gaps=list(gaps))
    c=Walker(**cfg)
    iv=c.inverse()
    rows=lower(c,N)
    print(tag,len(rows),'low',flush=True)
    hi=c.cover(verbose=True)
    item=dict(parameters=cfg,lower_pressure=str(c.left),upper_pressure=str(c.right),
              energy_floor=str(c.lower+c.shift),enthalpy_upper_numerator=str(iv[-1]),total_radial_cells=N,
              total=rows,core=hi)
    Path('range_'+tag+'.json').write_text(json.dumps(item,indent=1)+'\n')
    print(tag,len(hi),'high',time.time()-now,flush=True)
def many():
    for tag,t,end in [('C','1.68','1.84'),('D','1.84','2'),('B','1.615','1.68')]:
        try:build(tag,t,end)
        except ValueError as e:print(e,flush=True)
    try:build('A','1.595','1.615',points=96,below=True,radial=128,sub=5,count=4,gaps=['.28','.55','.85'])
    except ValueError as e:print(e,flush=True)
if __name__=='__main__': many()
