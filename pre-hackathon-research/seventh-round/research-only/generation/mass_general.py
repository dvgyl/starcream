"""Explore mass-coordinate inequalities for variable envelopes."""
exec(open('outer_case.py').read().split("if __name__=='__main__':")[0])
def reduced_levels(c):
    # Pressure-density lower bounds with nonincreasing ratio to P.
    # Before p_A the power law gives e/p >= (K^3 p_A)^(-1/4).
    slope=S*S//(1+quarter(c.km**3*c.P))
    edges=[]
    for j,(p,e) in enumerate(c.levels):
        edges.append((p,e,slope))
        if j+1<len(c.levels):
            slope=min(slope,e*S//c.levels[j+1][0])
    return edges

def mass_check(c,a,b,L,U=None,N=128,times=30):
    xs=factors(L)[0]
    coeff=3*(1+rt4(int(c.km**3*S**5/xs)))
    maxconst=ceil(3*b**3,xs*dn(c.E))
    xu=factors(U)[1] if U is not None else None
    t=coordinates(N)
    edges=reduced_levels(c)
    ps=[e[0] for e in edges]
    w=list(t)
    for it in range(1,times+1):
        y=0
        p=0
        volume=[0]*(N+1)
        crossing=S
        for i in range(N,0,-1):
            ml=t[i-1]
            dt=t[i]-ml
            radius=cubetop(w[i]*S**2)
            den=radius*S-2*a*ml
            if den<=0:return it,'horizon',-den
            slope=(ml*S**5//radius**3+a*p*S)//den
            inner=p+dt*slope//S
            ra,rb=rt4(inner*S**3),rt4(p*S**3)
            inc=ceil(4*dt*coeff*S**2,(ra+rb)*(ra*ra+rb*rb))
            correction=max(0,maxconst-coeff*S**3//(ra+1)**3)
            inc+=ceil(dt*correction,S)
            if p>0 and a>0:
                extra=max(maxconst,ceil(3*S**3,135*a*p),ceil(3*b*S,75*isqrt(xs*p)))
                inc=min(inc,ceil(dt*extra,S))
                pc=p*a**4//(xs*S**3)
                index=bisect_left(ps,pc)-1
                if index>=0:
                    _,eq,lam=edges[index]
                    e=min(eq,lam*pc//S)
                    inc=min(inc,ceil(3*b**3*dt,xs*e*S))
            if xu is not None:
                phys=p*a**4//(xu*S**3)
                if phys<=ps[-1]:
                    crossing=min(crossing,a*ml//radius)
                index=bisect_left(ps,phys)-1
                if index>=0:
                    inc=min(inc,ceil(3*b**3*dt,xs*edges[index][1]*S))
            volume[i]=inc
            p=inner
        if crossing>=c.goal and xu is not None:return it,'bridge',crossing
        if sum(volume)<S:return it,'volume',S-sum(volume)
        stable=True
        for i in range(1,N+1):
            y+=volume[i]
            if w[i]>y:
                w[i]=y
                stable=False
        if not stable:continue
        break
    return None, (y/S,w[N//2]/S,p/S),crossing/S

def probe(t='1.7',**kwargs):
    c=Star(t,**kwargs)
    print(t,kwargs,'H',c.hh[-1]/S,'tight',sum(z[3] for z in c.slabs)/S,flush=True)
    for iz in range(12,32):
        a=iz*S//100;b=a+S//1000
        m=mass_check(c,a,b,c.L,None,N=100,times=14)
        l=c.radial(a,b,N=160,it=14)
        if m[0] is None and l[0] is None:
            extra=mass_check(c,a,b,c.L,c.L+Q('.01'),N=100,times=14)
        else:extra=()
        num,d,z=c.high(a,a+S//10000,it=30)
        print(iz,'m',m[0] or round(m[1][0],4),'rad',l[0] or (round(l[1],4),round(l[2],4)),
               'extra',extra[:1] if extra and extra[0] else tuple(round(x,4) if isinstance(x,float) else x for x in extra[2:]),
               'hi',num,round(d/S,5),flush=True)
if __name__=='__main__':
    print(allowed(),flush=True)
    probe()
    probe(hcap='.055')
    probe('2',m='1.9999995',hcap='.055')
