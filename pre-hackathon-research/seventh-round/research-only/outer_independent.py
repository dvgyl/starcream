"""Recalculate the variable-crust inequalities with 34-place directed arithmetic."""
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
from fractions import Fraction as R
from math import isqrt
import sys,json
if not __debug__:
    raise SystemExit("Enable assertions.")
spec=spec_from_file_location('second',Path(__file__).resolve().with_name('independent.py'))
q=module_from_spec(spec)
spec.loader.exec_module(q)
B=q.B
up,down,ceil,read=q.high,q.low,q.over,q.scaled
k=R('0.0058')
def root(v,n):
    if n==4:return isqrt(isqrt(v))
    if n==2:return isqrt(v)
    if n!=3:raise ValueError(n)
    u=1<<(v.bit_length()//3+1)
    while True:
        r=(2*u+v//u**2)//3
        if r>=u:
            assert u**3<=v<(u+1)**3
            return u
        u=r

def rt(v,n):
    return root(v.numerator*B**n//v.denominator,n)

class Family(q.Model):
    def __init__(self,cfg):
        self.p=dict(count=5)
        self.N=96
        self.mass=R(cfg['m'])
        self.k=R(3)
        self.goal=R(cfg['goal'])
        self.lo_x,self.hi_x=q.powers(self.mass)
        self.n=R(cfg['t'])*q.NS
        self.u=R(cfg['end'])*q.NS
        assert q.N0<self.n<self.u<=2*q.NS
        self.pA=q.value(self.n,2)
        self.pB=q.value(self.u,2)
        self.edge=165*self.n/q.N0+3*(self.pB-self.pA)
        nodes=[self.n]+[n for n in q.nvec if self.n<n<self.u]+[self.u]
        limits=[165*n/q.N0-3*q.value(n,2) for n in nodes]
        assert all(x<y for x,y in zip(limits,limits[1:]))
        self.press=[(R('3.6'),R(165))]
        for j in range(1,33):
            x=q.N0+j*(self.n-q.N0)/32
            p=q.value(x,2)
            if p>self.press[0][0]:
                self.press.append((p,165*x/q.N0))
        self.press.append((self.pB,self.edge))
        slope=B*B//(rt(k**3*self.press[0][0],4)+1)
        self.limits=[]
        for i,(p,e) in enumerate(self.press):
            if i:
                slope=min(slope,down(self.press[i-1][1]/p))
            self.limits.append((up(p),down(e),slope))
        self.outer_cells=[]
        for j in range(160):
            a=R('3.6')*R(j,160)**4
            b=R('3.6')*R(j+1,160)**4
            h=ceil(rt(k**3*R('3.6'),4)+1,40)
            if a>=R('.01'):
                h=min(h,ceil(rt(b-R('.01'),2)+1-rt(a-R('.01'),2),40))
            J=down((b-a)*B/(B+rt(k**3*b,4)+1))
            self.outer_cells.append((down(a),up(b),up(b-a),h,0,J,None))
        for (p,e),(r,f) in zip(self.press,self.press[1:]):
            pieces=-((p-r)*12//1)
            width=(r-p)/pieces
            for j in range(pieces):
                a=p+j*width
                b=a+width
                self.outer_cells.append((down(a),up(b),up(width),up(width/(a+e)),0,
                                        down(width*e/(e+b)),None))
        self.outer_cells.reverse()
    def pressure_grid(self,i):
        assert i==0
        return self.outer_cells,self.edge

    def total(self,a,b,lower,upper,maxsteps):
        X=q.powers(lower)[0]
        Xup=q.powers(upper)[1] if upper is not None else None
        F=rt(81*k**3*B/X,4)+1
        C=ceil(b**3,55*X*B)
        # C is the upper bound on dy/dt at the energy threshold.
        m=[B-B*j**4//100**4 for j in range(100,-1,-1)]
        vol=m[:]
        for it in range(1,maxsteps+1):
            P=0
            increments=[]
            z=B
            for i in range(100,0,-1):
                x=m[i-1]
                width=m[i]-x
                w=root(vol[i]*B*B,3)+1
                grav=w*B-2*x*a
                if grav<=0:return it,'horizon',-grav
                # Exact common denominator for both positive gradient terms.
                step=width*(x*B**4+a*P*w**3)//(w**3*grav)
                Pint=P+step
                p=rt(R(P,B),4)
                r=rt(R(Pint,B),4)
                upper_integral=ceil(4*F*width*B**2,(p+r)*(p*p+r*r))
                tail=max(0,C-F*B**3//(r+1)**3)
                candidates=[upper_integral+ceil(tail*width,B)]
                if P and a:
                    gr=max(C,ceil(B**3,45*a*P),ceil(b*B,25*isqrt(P*X)))
                    candidates.append(ceil(width*gr,B))
                    ref=a**4*P//(X*B**3)
                    for pressure,e,slope in reversed(self.limits):
                        if pressure<ref:
                            energy=min(e,slope*ref//B)
                            candidates.append(ceil(3*width*b**3,energy*X*B))
                            break
                if Xup:
                    pf=a**4*P//(Xup*B**3)
                    if pf<=self.limits[-1][0]:
                        z=min(z,a*x//w)
                    for pressure,e,slope in reversed(self.limits):
                        if pf>pressure:
                            candidates.append(ceil(3*width*b**3,e*X*B))
                            break
                increments.append(min(candidates))
                P=Pint
            if Xup and z>=down(self.goal):
                return it,'bridge',z
            if sum(increments)<B:
                return it,'volume',B-sum(increments)
            cumulative=0
            for j,v in enumerate(reversed(increments),1):
                cumulative+=v
                vol[j]=min(vol[j],cumulative)
        raise ArithmeticError((a,b,lower,upper,maxsteps,z,cumulative))

def repeat(item):
    c=Family(item['params'])
    assert c.edge==R(item['energy']) and c.pB==R(item['pressure'])
    h=sum(row[3] for row in c.outer_cells)
    # Use 128 factors to bound the exponential.
    z0=(1-R(2,5)/(1-R(h,32*B))**128)/2
    assert h<B and z0>=c.goal
    volume=[]
    bridge=[]
    horizons=[]
    core=[]
    changes=0
    z=0
    for x,y,rows in item['total']:
        a,b=read(x),read(y)
        assert z==a<b<=3*B//10
        m=c.mass
        for l,u,limit,result,margin in rows:
            assert R(l)==m and m is not None
            upper=R(u) if u is not None else None
            assert upper is None or upper>m
            k,rule,value=c.total(a,b,m,upper,limit)
            if k!=limit or rule!=result:changes+=1
            if rule=='volume':volume.append(value)
            if rule=='bridge':bridge.append(value)
            if rule=='horizon':horizons.append(value)
            m=upper
        assert m is None
        z=b
    assert z==3*B//10
    z=down(c.goal)
    for x,y,lim,gap,saved in item['core']:
        a,b=read(x),read(y)
        assert z==a<b<=B//2
        v=c.outer(a,b,0)
        k,d=c.inside(a,b,0,v,lim)
        if k!=lim:changes+=1
        core.append(d)
        z=b
    assert z==B//2
    assert min(core)>0 and min(volume)>0 and min(bridge)>=down(c.goal)
    return dict(t=str(c.n/q.NS),end=str(c.u/q.NS),mass=str(c.mass),different=changes,
                volumes=len(volume),bridges=len(bridge),horizons=len(horizons),core=len(core),
                min_volume=str(min(volume)),min_core=str(min(core)),min_bridge=str(min(bridge)),
                final_bridge=str(down(z0)))

def main():
    q.load_inputs(Path(sys.argv[1]))
    file=Path(sys.argv[2])
    data=json.loads(file.read_bytes())
    out=[]
    for group in data['families']:
        n=R(group['first'])
        for row in group['ranges']:
            r=repeat(row)
            assert R(r['t'])==n and R(r['mass'])==R(group['mass'])
            n=R(r['end'])
            out.append(r)
            print(r,file=sys.stderr,flush=True)
        assert n==2
    print(json.dumps(dict(sha256=q.sha(file),checker_sha256=q.sha(Path(__file__)),
                          common_sha256=q.sha(Path(q.__file__)),scale=str(B),results=out),indent=1))

if __name__=="__main__":main()
