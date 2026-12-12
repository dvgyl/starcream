"""Two new barotropes. Use the read-only interval library for regular stellar integration."""
import os,sys,types,importlib.util
sys.dont_write_bytecode=True
from stellar import *
assert __debug__
os.environ['STARCREAM_TOV_ARITHMETIC']='integer'
libdir=ROOT/'starcream/qcd'
pkg=types.ModuleType('local_ode');pkg.__path__=[]
sys.modules['local_ode']=pkg
dependencies={}
for dep in ['integer_intervals','eos','validated_tov']:
    src=libdir/(dep+'.py')
    dependencies[dep]=filehash(src)
    spec=importlib.util.spec_from_file_location('local_ode.'+dep,src)
    module=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=module
    spec.loader.exec_module(module)
ode=module;ball=ode.ball
assert ode.INTEGER and ode.E0==200
scale=2**256
assert ball(1).lo==scale
def endpoints(u,D=10**15):
    return [u.lo*D//scale,-(-u.hi*D//scale)]
models={
 'fixed':('1.186','2.163','167.8',37,'3.33004073444','1.584125910098','47.97343791'),
 'variable':('1.1','1.846','165',35,'3.55433987187','1.62278007155','48.092463108')}
def define(name):
    x,p,e,b,j,end,pc=map(F,models[name])
    e1=(e+p)*x/n0-p
    ej=e1+b*(j-p)
    crust=cr if name=='fixed' else [(F(0),e-3*p),(p,e)]
    assert crust[-1]==(p,e)
    return x,p,e,e1,b,j,ej,end,crust,pc
def integrate(name,central):
    x,p,e,e1,b,j,ej,end,crust,pc=define(name)
    C=ej-3*j
    pstart,Y=ode.center(central/200,ball(C/200),ball(3))
    counts=[0]
    def propagate(state,high,low,intercept,slope):
        assert high>low and slope>=3
        return ode.integrate_layer(state,high,low,ball(intercept/200),ball(slope),counts,14,ball('1e-20'))
    Y=propagate(Y,pstart,ball(j/200),C,F(3))
    Y=propagate(Y,ball(j/200),ball(p/200),e1-b*p,b)
    if e1>e:
        X,Z,y,v=Y
        ratio=(e+p)/(e1+p)
        V=Z+X*ball(p/200)
        Y=(X,Z,y-X*ball((e1-e)/200)/V,ball(ratio)*v+ball(1-ratio)*(1-2*Z)/V)
    for (u,r),(w,t) in reversed(list(zip(crust,crust[1:]))):
        slope=(t-r)/(w-u)
        Y=propagate(Y,ball(w/200),ball(u/200),r-slope*u,slope)
    X,Z,y,v=Y
    y=y-ball(crust[0][1]/200)*X/Z
    radius=(X/(ball(800*ode.K)*ode.arb.pi())).sqrt()
    M=radius*Z/ball(ode.SOLAR_KM)
    # Group the tidal denominator by powers of compactness.
    z=Z
    d=1-2*z
    lin=d*d*(2-2*z-y*d)
    coeff=[12-6*y,30*y-48,52-44*y,12*y-8,8+8*y]
    denom=sum(coeff[k]*z**(k+1) for k in range(5))+3*lin*d.log()
    assert denom>0 and v>0 and lin>0
    lam=16*lin/(15*denom)
    result=dict(mass=endpoints(M),radius_km=endpoints(radius),tidal=endpoints(lam),radial=endpoints(v),steps=counts[0])
    print(name,endpoints(central),result,flush=True)
    return result
def root(q,b):
    # Floor of a rational b-th root with 30 decimal places.
    T=10**30; u=fl(q*T**b)
    x=1<<((u.bit_length()+b-1)//b)
    while True:
        t=((b-1)*x+u//x**(b-1))//b
        if t>=x:break
        x=t
    assert x**b<=u<(x+1)**b
    return F(x,T),F(x+1,T)
def power(q,b):
    l,h=root(q,b)
    return l*q,h*q
def geometry(name):
    x,p,e,e1,b,j,ej,end,crust,pc=define(name)
    b=int(b)
    assert all(f-r>=3*(w-u) for (u,r),(w,f) in zip(crust,crust[1:]))
    if name=='variable':
        assert e==165 and p<=F('3.6') and p**3<=F('.0058')**3*crust[0][1]**4 and p<=F('.01')+(crust[0][1]/80)**2
    assert e1>=e and (e1+p)/x==(e+p)/n0
    l,h=root(((ej+j)/(e1+p))**b,b+1);a=x*l;c=x*h
    assert x<a<c<end
    # Bound the pressure on each side of the algebraic join by convexity.
    def check(left,right,calc):
        n=knots(left,right) if left<right else [left]
        slack=[]; tol=[]
        for s,t in zip(n,n[1:]):
            lo_,hi_,deriv=calc(s)
            slack.extend([lo_-at(L,s),lo_+deriv*(t-s)-at(L,t)])
            tol.extend([at(U,s)-hi_,at(U,t)-calc(t)[1]])
        assert all(z>=0 for z in slack+tol)
        return len(n)-1
    def ramp(s):
        r,t=power(s/x,b)
        return p+(e1+p)*(r-1)/(b+1),p+(e1+p)*(t-1)/(b+1),(e1+p)*r/(b*s)
    def core(s):
        y=power(s/c,3)[0];z=power(s/a,3)[1]
        return j+(ej+j)*(y-1)/4,j+(ej+j)*(z-1)/4,(ej+j)*y/(3*s)
    segments=check(n0,x,lambda s:(p,p,0))+check(x,a,ramp)+check(c,end,core)
    assert at(L,c)<ramp(a)[0] and core(c)[1]<at(U,a)
    assert core(end)[0]<=at(U,end)
    right=end+F('0.00000000002')
    assert core(right)[0]>at(U,right)
    # dP/d(mu^4/4) = n/mu^3. The switch solves the endpoint area condition.
    sw=[]
    for t in [a,c]:
        n=F('.16')*t
        mu=(ej+j)/n
        w=n/mu**3; wh=F('6.47')/2600**3
        C=ej-3*j
        assert w<wh
        switch=(2600*F('6.47')-C-4*3823)/(wh-w)
        assert mu**4<switch<2600**4
        pressure=(w*switch-C)/4
        assert pressure>270
        sw.append(pressure)
    return dict(cells=segments,join_n_over_nsat=[str(a),str(c)],exit=[str(end),str(right)],
        switch_P_1e15=[fl(min(sw)*10**15),ce(max(sw)*10**15)],parameters=list(models[name]))
def run(name):
    geom=geometry(name)
    print(name,geom,flush=True)
    pc=define(name)[-1]
    target=14*10**14
    lo=pc-F('0.00000003');hi=pc+F('0.00000003')
    heavy=integrate(name,ball(269))
    assert heavy['mass'][0]>208*10**13
    lower=integrate(name,ball(lo));upper=integrate(name,ball(hi))
    assert lower['mass'][1]<target<upper['mass'][0]
    allstars=integrate(name,ball(lo).union(ball(hi)))
    assert allstars['tidal'][1]<580*10**15
    obj=dict(scale=10**15,dependencies=dependencies,inputs=hashes,name=name,geometry=geom,heavy=heavy,
        central_P=['269',str(lo),str(hi)],below=lower,above=upper,family=allstars)
    Path('artifacts/witness-'+name+'.json').write_text(json.dumps(obj,separators=(',',':'))+'\n')
if __name__=='__main__':
    for name in sys.argv[1:] or ['variable','fixed']:run(name)
