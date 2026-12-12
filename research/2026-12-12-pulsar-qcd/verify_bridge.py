"""Second check of the mass-fraction bridge, using a finer mesh and rational bounds."""
from verify_star import *
def upper_cube(y):
    a=0;b=1<<39
    while b-a>1:
        t=(a+b)//2
        if t**3<y*2**117:a=t
        else:b=t
    return F(b,2**39)
def root(x):return F(isqrt(isqrt(floor(x*2**160))),2**40)
def check(a,b,last,pb):
    def rd(y):return F(floor(y*2**56),2**56)
    def ru(y):return F(ceil(y*2**56),2**56)
    M=192; edges=[1-F(i,M)**4 for i in range(M,-1,-1)]
    Y=edges[:]; X=F('0.0001377'); P=[F(0)]*(M+1)
    fac=3*(root(F('.0058')**3/X)+F(1,2**40))
    v=3*b**3/X
    for step in range(1,50):
        cross=True; inc=[0]*M
        for i in reversed(range(M)):
            w=upper_cube(Y[i+1]); t=edges[i];delta=edges[i+1]-t
            z=a*t/w
            if 2*z>=1:return 'horizon'
            P[i]=rd(P[i+1]+delta*(t/w**4+a*P[i+1]/w)/(1-2*z))
            p=P[i+1]*a**4/X
            if p<=pb and (z<F(1,8) or t<F('.43')):cross=False
            j=root(P[i]);k=root(P[i+1])
            lim=4*fac/((j+k)*(j*j+k*k))+max(0,v/165-fac/j**3)
            if p>F('3.36'):lim=min(lim,v/min(last*150,165+8*(p-F('3.36'))))
            elif p>F('.01'):
                e=min(165,80*F(isqrt(floor((p-F('.01'))*2**100)),2**50))
                if e:lim=min(lim,v/e)
            inc[i]=ru(delta*lim)
        s=0
        for i,y in enumerate(inc):
            s+=y;Y[i+1]=min(Y[i+1],s)
        if s<1:return 'volume'
        if cross:return 'crossing'
    raise ValueError((a,b,last))
src=json.loads(Path('artifacts/bridge.json').read_text())
assert reference(F('1.949'))>B*1000*F(src['X'])
assert all(150*n>=165+8*(p-F('3.36')) for n,p in up if n>=N)
assert interp(up,N)<F('3.36')
stats=[];edge=F('1.4')
for group in src['groups']:
    assert F(group['low'])==edge
    bound=interp(up,F(group['high']));x=0
    for a,b,*_ in group['rows']:
        assert F(a)==x<F(b)
        stats.append(check(x,F(b),edge,bound))
        x=F(b)
    assert x==F('.5')
    edge=F(group['high'])
assert edge==2
print(len(stats))
Path('artifacts/second-bridge.json').write_text(json.dumps(dict(mesh=192,verdicts=stats))+'\n')
