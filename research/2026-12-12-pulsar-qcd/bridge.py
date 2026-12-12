"""A single lower mass scale covers the unbounded interval of physical masses."""
from stellar import *
Z=1<<68
def cbrt_up(n):
    if not n:return 0
    u=1<<((n.bit_length()+2)//3)
    while True:
        w=(2*u+n//(u*u))//3
        if w>=u:return u+(u**3<n)
        u=w
def rt4(v):return isqrt(isqrt(v*Z**3))
def ratio(a,b):return -(-a//b)
# X is below the bound for every reference mass. Units here use unscaled MeV/fm^3.
X=F('0.0001377')
assert X*Q*S<xmass(F('1.949'))
K=F('.0058')
F4=ce(3*(isqrt(isqrt(fl(K**3*Z**4/X)))+1))
def trial(lim,P,l,r,N=128):
    # lim is the last density at which the upper edge is required for this comparison.
    a=fl(l*Z); b=ce(r*Z)
    top=fl(lim*150*Z)
    C=ratio(3*b**3*X.denominator,Z**2*X.numerator*165)
    T=[Z-(N-i)**4*(Z//N**4) for i in range(N+1)]
    assert Z%N**4==0
    Y=T.copy(); pr=[0]*(N+1)
    for step in range(1,41):
        sums=[0]*N
        tmin=zmin=Z
        for i in range(N-1,-1,-1):
            L=T[i];h=T[i+1]-L;w=cbrt_up(Y[i+1]*Z**2)
            if 2*a*L>=w*Z:return ['horizon',step,i]
            G=(L*Z**4//w**4+a*pr[i+1]//w)*w*Z//(w*Z-2*a*L)
            pr[i]=pr[i+1]+G*h//Z
            physical=pr[i+1]*a**4*X.denominator//(Z**4*X.numerator)
            if physical<=P*Z:
                zmin=min(zmin,a*L//w); tmin=min(tmin,L)
            a0,a1=rt4(pr[i]),rt4(pr[i+1])
            inc=ratio(4*F4*h*Z**2,(a0+a1)*(a0*a0+a1*a1))
            inc+=ratio(h*max(0,C-F4*Z**3//a0**3),Z)
            e=min(165*Z,isqrt(6400*max(0,physical-Z//100-1)*Z))
            if physical>ce(F('3.36')*Z):
                e=min(top,165*Z+8*(physical-ce(F('3.36')*Z)))
            if e>0:inc=min(inc,ratio(3*b**3*h*X.denominator,Z**2*e*X.numerator))
            sums[i]=inc
        tot=0
        for i,x in enumerate(sums):
            tot+=x
            Y[i+1]=min(Y[i+1],tot)
        if tot<Z:return ['volume',step,Z-tot]
        if zmin*8>=Z and tmin*100>=43*Z:return ['core',step,zmin,tmin]
def build():
    groups=[('1.4','1.60'),('1.6','1.75'),('1.75','1.9'),('1.9','2')]
    for n,p in zip(XK,U):assert 150*n>=165+8*(p-F('3.36'))
    data=[]
    for low,high in groups:
        P=at(U,F(high))
        def split(a,b):
            z=trial(F(low),P,a,b)
            if z:return [[str(a),str(b),*z]]
            if b-a<F('0.0001'):raise ValueError((low,high,a,b))
            return split(a,(a+b)/2)+split((a+b)/2,b)
        rows=split(F(0),F(1,2))
        data.append(dict(low=low,high=high,rows=rows))
        print(low,high,len(rows),flush=True)
    return dict(X=str(X),scale=Z,groups=data)
if __name__=='__main__':
    Path('artifacts/bridge.json').write_text(json.dumps(build(),separators=(',',':'))+'\n')
