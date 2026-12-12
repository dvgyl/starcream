"""An independent numerical search for a pressure-band witness. No interval conclusions here."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from stellar import cr,XK,L,U
grid=np.array(XK,float)
def trial(x2,variable=False,slope=37,rise=None):
    if variable:
        x1=1.1;p0=1.846;e0=165
        p=[0.,p0];E=[e0-3*p0,e0]
    else:
        x1=1.186;p0=2.163;e0=167.8
        p,E=np.array(cr,float).T.tolist()
    e1=(e0+p0)*x1/1.1-p0
    def curve(x):
        return p0+(e1+p0)*((x/x1)**(1+1/slope)-1)/(1+slope**-1)/slope
    p2=curve(x2);e2=e1+slope*(p2-p0)
    p.extend([p0,p2]);E.extend([e1,e2])
    p=np.array(p);E=np.array(E)
    def css(t):return p2+(e2+p2)*((t/x2)**(4/3)-1)/4
    top=brentq(lambda t:css(t)-np.interp(t,grid,np.array(U,float)),x2,2)
    j=np.r_[grid[grid<top],x1,x2,top];pred=np.where(j<x2,np.maximum(p0,curve(j)),css(j))
    gap=(pred-np.interp(j,grid,np.array(L,float))).min()
    return p,E,gap,top
def compute(p,E,pc,precision=1e-9):
    A=3.62730125399452e-5;C=E[-1]-3*p[-1]
    def rg(r,t,mode):
        m,b,h=t; e=C+3*b if mode==0 else np.interp(b,p,E)
        z=m/r;u=A*r*r;D=z+u*b;B=1-2*z
        j=e*u/D;y=h+j
        dp=-(e+b)*D/r/B
        dy=-(y*y+y*(1-u*(e-b))/B+(u*(5*e+9*b)-6)/B-4*(D/B)**2)/r
        dj=-j*((u*e-3*z)/r+u*dp)/D
        return [u*e,dp,dy-dj]
    def event(r,t,mode):return t[1]-(p[-1] if mode==0 else 0)
    event.terminal=True
    ec=C+3*pc
    t=solve_ivp(rg,(1e-4,15),[A*ec*1e-12/3,pc,2-ec/(ec/3+pc)],rtol=precision,atol=precision*1e-3,events=event,args=(0,),first_step=1e-5,method='DOP853')
    assert t.success and t.status==1
    m=t.y[0,-1];r=t.t[-1]
    res=solve_ivp(rg,(r,15),t.y[:,-1],rtol=precision,atol=precision*1e-3,events=event,args=(1,),method='DOP853')
    assert res.success and res.status==1
    m,b,y=res.y[:,-1];z=m/res.t[-1]
    Lm=(16/15)*(1-2*z)**2*(2+2*z*(y-1)-y)/(2*z*(6-3*y+3*z*(5*y-8))+4*z**3*(13-11*y+z*(3*y-2)+2*z**2*(1+y))+3*(1-2*z)**2*(2-y+2*z*(y-1))*np.log(1-2*z))
    return m,Lm,res.t[-1]*1.476625
def scan(x,var,slope):
    p,E,gap,top=trial(x,var,slope)
    f=lambda c:compute(p,E,c)[0]-1.4
    pc=brentq(f,30,70,xtol=1e-8)
    print(x,var,slope,gap,top,compute(p,E,269)[0],pc,compute(p,E,pc),flush=True)
if __name__=='__main__':
    for x in [1.4643,1.4644,1.4645,1.4646]:scan(x,False,37)
    for x in [1.49,1.50,1.51,1.52,1.53]:scan(x,True,35)
