"""Independent integration in log enthalpy density. This check uses floating point."""
from fractions import Fraction as F
import numpy as np,json,csv
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from math import log,exp
src=Path(__file__).resolve().parents[2]/'starcream/qcd/hebeler.csv'
km=1.3271244e17/299792458**2
A=4*np.pi*km**2*6.67430e-11*1.602176634e38/299792458**4
def solve(key,pc):
    if key=='fixed':
        with src.open() as f:
            table=[(float(a['p_soft']),float(a['e_soft'])) for a in csv.DictReader(f) if float(a['n_over_nsat'])!=.00625]
        (l,r),(s,t)=table[:2];table.insert(0,(0,r-l*(t-r)/(s-l)))
        p0,e0=table[-1]
        top,b,x=3.33004073444,37,1.186
    else:
        p0,e0=1.846,165
        table=[(0,e0-3*p0),(p0,e0)]
        top,b,x=3.55433987187,35,1.1
    e1=(e0+p0)*x/1.1-p0
    ej=e1+b*(top-p0)
    ec=ej+3*(pc-top)
    table.extend([(p0,e1),(top,ej),(pc,ec)])
    r=.001
    # Instead of the metric derivative use its continuous density-corrected form.
    y=[r,A*ec*r**3/3,2-ec/(ec/3+pc),1]
    pressure=pc-A*(pc+ec)*(pc+ec/3)*r**2/2
    for (p,e),(q,f) in reversed(list(zip(table,table[1:]))):
        if p==q:
            R,M,h,v=y
            y[-1]=((e+p)*v+(f-e)*(R-2*M)/(M+A*R**3*p))/(f+p)
            continue
        b=(f-e)/(q-p)
        def rhs(u,state):
            r,m,h,v=state;z=m/r;X=A*r*r
            w=exp(u);p1=p+(w-(p+e))/(b+1);e1=w-p1
            d=1-2*z;D=z+X*p1;T=D/d;J=e1*X/D;Y=h+J
            tide=-(Y**2+Y*(1-X*(e1-p1))/d+(X*(5*e1+9*p1)-6)/d-4*T*T)
            tide+=J*(X*e1-3*z-X*w*T)/D
            radial=b+v*((1-b)*T+X*w/d-3)+v**2*(4*T-2*X*p1/d+T*T)
            return -np.array([r,X*e1*r,tide,radial])/((b+1)*T)
        ans=solve_ivp(rhs,(log(p+e+(b+1)*(pressure-p)),log(p+e)),y,method='DOP853',rtol=3e-12,atol=1e-14)
        assert ans.success
        y=ans.y[:,-1].copy()
        pressure=p
    r,m,y,v=y;z=m/r
    q=2-y+2*z*(y-1)
    inv=2*z*(6-3*y+3*z*(5*y-8))+4*z**3*(13-11*y+z*(3*y-2)+2*z*z*(1+y))+3*(1-2*z)**2*q*log(1-2*z)
    return dict(mass=m,radius_km=r*km,tidal=16*(1-2*z)**2*q/(15*inv),radial=v)
if __name__=='__main__':
    repeat={}
    for key in ['fixed','variable']:
        cert=json.loads(Path('artifacts/witness-'+key+'.json').read_text())
        root=brentq(lambda pc:solve(key,pc)['mass']-1.4,46,50,xtol=1e-11)
        assert F(cert['central_P'][1])<root<F(cert['central_P'][2])
        repeat[key]=dict(central_pressure=root,heavy=solve(key,269),family=solve(key,root))
        for name in ['heavy','family']:
            for k,x in repeat[key][name].items():
                a,b=cert[name][k]
                assert a/1e15-5e-7*max(1,x)<x<b/1e15+5e-7*max(1,x),(key,k,x,a,b)
        print(repeat[key],flush=True)
    Path('artifacts/numerical.json').write_text(json.dumps(repeat,separators=(',',':'))+'\n')
