"""Check the changed-crust star with SciPy DOP853 and a radius-coordinate core."""
import json
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from eos_family import HERE,E0,LENGTH,SOLAR,explicit_eos

def star(eq,pc):
    piece=np.array(eq.rows)
    piece[:,:3]/=E0;pc/=E0
    i=np.searchsorted(piece[:,1],pc)
    lo,_,el,b=piece[i];ec=el+b*(pc-lo)
    x0=1e-8;dpc=-(ec+pc)*(ec/3+pc)/2
    y0=2+x0*(-ec/3-11*pc-b*(ec+pc))/7
    def tide(x,z,y,p,e,b):
        d=1-2*z;w=e+p
        return -y*y+(6-y*(1-x*(e-p))-x*(5*e+9*p+b*w))/d+4*((z+x*p)/d)**2
    def core(x,st):
        p,u,y=st;e=el+b*(p-lo);z=x*u
        return -(e+p)*(u+p)/(2*(1-2*z)),(e-3*u)/(2*x),tide(x,z,y,p,e,b)/(2*x)
    def match(x,st):return st[0]-lo
    match.terminal=True
    rtol=1.2e-12
    run=solve_ivp(core,(x0,4.),[pc+dpc*x0,ec/3+b*dpc*x0/5,y0],events=match,method="DOP853",rtol=rtol,atol=2e-14)
    x=run.t_events[0][0];_,u,y=run.y_events[0][0];z=x*u
    for j in reversed(range(i)):
        lp,hp,e,b=piece[j];ehi=e+b*(hp-lp)
        y-=x*(piece[j+1,2]-ehi)/(z+x*hp)
        w=ehi+hp;bh=b+1;h=-math.log1p((lp-hp)*bh/w)/bh
        def field(t,st):
            x,z,y=st;p=hp+w*math.expm1(-bh*t)/bh;d=e+b*(p-lp)
            f=(1-2*z)/(z+x*p)
            return 2*x*f,(x*d-z)*f,tide(x,z,y,p,d,b)*f
        run=solve_ivp(field,[0,h],[x,z,y],method="DOP853",rtol=rtol,atol=2e-14)
        if not run.success: raise ArithmeticError(run.message)
        x,z,y=run.y[:,-1]
    y-=x*piece[0,2]/z
    d=1-2*z;h=2-y+2*z*(y-1)
    den=2*z*(6-3*y+3*z*(5*y-8))+4*z**3*(13-11*y+z*(3*y-2)+2*z*z*(1+y))+3*d*d*h*math.log1p(-2*z)
    rad=LENGTH*math.sqrt(x)
    return [z*rad/SOLAR,rad,16*d*d*h/(15*den)]

def example(name,branch,crust,jump):
    eq=explicit_eos(branch,1.1,2,1/3,jump,crust=crust)
    p=brentq(lambda p:star(eq,p)[0]-1.4,47.89,47.92,xtol=1e-11)
    result=dict(case=name,pc_heavy=270,heavy=star(eq,270),p14=p,at_1p4=star(eq,p))
    def check(observed,part,key,tolerance):
        record=json.loads((HERE/f"{name}.{part}.interval.json").read_bytes())
        lo,hi=[int(v)/2**record["bits"] for v in record[key]]
        if observed<lo-tolerance or observed>hi+tolerance:
            raise ArithmeticError(f"DOP853 disagrees with the {key} interval for {name}.")
    check(result["heavy"][0],"heavy","mass",2e-8)
    check(result["at_1p4"][1],"family","radius",2e-7)
    check(result["at_1p4"][2],"family","tidal",.00002)
    return result

if __name__=="__main__":
    output=dict(method="SciPy DOP853, regular expansion to first order in r^2, no interval bounds",
                fields=["M","radius_km","Lambda"],**example("crust_witness","soft","bent",52.642))
    output["released_curve"]=example("released_crust208","K-low","full",51.485)
    (HERE/"dop853_check.json").write_text(json.dumps(output,indent=2)+"\n")
