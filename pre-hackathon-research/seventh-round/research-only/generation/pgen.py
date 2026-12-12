"""Generate a single-pressure certificate."""
import os,time
from pathlib import Path
exec(Path("pressure_check.py").read_text().split("if __name__ ==")[0].replace('Path(__file__).resolve().parent','Path.cwd()'))
b.read(Path(os.environ["ROOT"]))
down=b.down
src=Path('band_check.py').read_text()
exec("class Probe(Single):\n"+src[src.index('    def cover(self,'):])
params=Path('tail_gen.py').read_text()
exec(params[params.index('def lower('):params.index('def build(')])
def run(tag,t,pressure,m='2.0799995',cap='1/3',start='.1',radial=88,sub=3,count=4,gaps=(),N=160,probe=False):
    config=dict(pressure=pressure,t=t,mass=m,cap=cap,points=1,below=False,start=start,radial=radial,sub=sub,count=count,gaps=list(gaps))
    c=Probe(**config)
    if probe:
        print(tag,flush=True)
        for i in range(len(gaps)+1):
            print(i,[(z,k,round(d/S,6)) for z in ['.254','.256','.258','.26'] for a in [down(Q(z))]
                   for k,d,v in [c.one(a,a+S//100000,i,56)]],flush=True)
        return
    lo=lower(c,N)
    print(tag,len(lo),'low',flush=True)
    hi=c.cover(verbose=True)
    item=dict(parameters=config,energy_floor=str(c.limit),koehn_ceiling=str(b.edge(b.upper,c.nt)),
              enthalpy_upper_numerator=str(c.inverse()[-1]),total_radial_cells=N,total=lo,core=hi)
    Path('press_'+tag+'.json').write_text(json.dumps(item,indent=1)+'\n')
    print(tag,len(hi),'core',flush=True)
if __name__=='__main__':
    p=['.3','.6','1','1.6','2.5','4.5']
    for t,h in [('1.65','11'),('1.65','11.5'),('1.65','12'),('1.6','9.885'),('1.61','10.1')]:
        run(t+'-'+h,t,h,gaps=p,probe=True)
