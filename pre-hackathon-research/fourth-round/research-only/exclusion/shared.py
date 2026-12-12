"""Check larger boxes with common parameter increments in each source column."""
from pathlib import Path
from tempfile import TemporaryDirectory
import runpy
import json
import sys
import subprocess
import ctypes as ct
G=Path(__file__).resolve().parent
check=runpy.run_path(str(G/'check.py'))
np=check['np']
def bind(temp):
    output=Path(temp)/'shared.so'
    subprocess.run(['clang',*check['FLAGS'],str(G/'shared.c'),'-lm','-o',str(output)],check=True)
    lib=ct.CDLL(str(output))
    lib.coherent.argtypes=[ct.c_int]*4+[ct.c_void_p]*2
    lib.coherent.restype=None
    return lib

def evaluate(lib,ns,widths,who,maps,total,budgets,foreground):
    count=len(widths)
    widths=np.array(widths,dtype=np.int32)
    assert widths.shape==(count,2) and count==len(who)
    out=np.empty((count,784,4),dtype=np.int64)
    supports=sorted(set().union(*maps))
    denominator=check['WT']*total*check['DEN']
    results=[]
    for n in ns:
        sums=[[[0,0,0,0] for t in range(784)] for k in range(count)]
        for p in supports:
            lib.coherent(*p,n,count,widths.ctypes.data,out.ctypes.data)
            for k,index in enumerate(who):
                w=maps[index].get(p,0)
                if not w:continue
                v=out[k]
                dst=sums[k]
                for t in v[:,3].nonzero()[0]:
                    C,B,H,E=v[t].tolist()
                    d=dst[t]
                    d[0]+=w*C
                    d[1]+=w*B
                    d[2]+=w*H
                    d[3]+=abs(w)*E
        for k,index in enumerate(who):
            coeffs=sums[k]
            projections=[check['ceiling']((c+abs(b)+abs(g)+e)*check['UNIT'],denominator)
                for c,b,g,e in coeffs]+foreground[index]
            largest=max(0,max(projections))
            gap=budgets[index]['required']-32*largest
            maxima=[t for t,z in enumerate(projections) if z==largest]
            pieces=[{'column':t,'integers':list(map(str,coeffs[t]))} for t in maxima if t<784]
            row={'budget_index':index,'width_micro':widths[k].tolist(),
                'box_micro':check['box'](widths[k].tolist()),'axis':n,'max_column':largest,
                'max_indices':maxima,'gap':gap,'upper':projections,
                'upper_sha256':check['canonical'](projections),'max_source_terms':pieces}
            print(n,widths[k].tolist(),index,largest,gap,maxima,flush=True)
            results.append(row)
    return results

def main():
    if len(sys.argv)!=4 or not __debug__:
        sys.exit('Use python3 -IB shared.py PROJECT_ROOT NEW_OUTPUT_PATH pilot|full')
    path=Path(sys.argv[2])
    mode=sys.argv[3]
    assert not path.exists() and mode in ('pilot','full')
    maps,total,summary=check['prepare'](Path(sys.argv[1]))
    fg=check['foreground'](maps,total)
    widths=[(5,10),(7,14),(10,10),(30,60),(40,40),(50,100),(60,120),(250,500)]
    who=[1,1,1,0,0,0,0,0]
    ns=[2,4,8,16,32]
    if mode=='full':
        widths=[(5,10),(7,14),(10,10),(40,40),(50,50),(52,52),(50,100),(60,120),(65,130),(100,100),(110,110),(140,140)]
        who=[1,1,1,0,0,0,0,0,0,0,0,0]
        ns.extend([64,128])
    summary.update({'mode':mode,'scope':'Research test of a shared pair of lens parameters for each source column.',
        'source_sha256':{name:check['digest'](G/name) for name in ('check.py','columns.c','shared.py','shared.c')},
        'input_sha256':{str(p):d for p,d in check['INPUT'].items()},
        'amplitude_cap':32,'sky_minimum':[-15,1000],'signal_denominator':check['UNIT'],
        'coefficient_denominator':2**56,'node_denominator':6000000*2**30,'source_mean_denominator':check['DEN'],
        'max_source_terms_order':['centre','b_slope','shear_slope','absolute_remainder'],
        'max_source_terms_denominator':str(check['WT']*total*check['DEN']),
        'parameter_units':'Half-widths are in millionths. The centre is b=1.2 and gamma1=-0.178.',
        'column_rule':'Sum centre and slopes with signed kernel weights. Sum the error with absolute weights. Add the absolute values of the two resulting slopes and the error to the centre. Round the result up.',
        'interpretation':'Only a strictly positive gap proves exclusion. A nonpositive gap leaves the question open.'})
    with TemporaryDirectory() as temp:
        lib=bind(temp)
        summary['results']=evaluate(lib,ns,widths,who,maps,total,summary['budgets'],fg)
    summary['worst']=[{'width_micro':width,'budget_index':index,
        'gap':min(r['gap'] for r in summary['results'] if r['width_micro']==list(width) and r['budget_index']==index)}
        for width,index in zip(widths,who)]
    with path.open('x') as f:
        json.dump(summary,f,separators=(',',':'),sort_keys=True)
        f.write('\n')
    print(check['digest'](path),flush=True)
if __name__=='__main__':
    main()
