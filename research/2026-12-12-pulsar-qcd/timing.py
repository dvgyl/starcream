"""Exact extraction, closed-cell transport certificates and threshold sensitivity."""
from grids import *
from fractions import Fraction as F
from math import lcm
from bisect import bisect_left, bisect_right
from itertools import accumulate
def integer(x):
    # The denominator is a power of two.
    pairs=[v.as_integer_ratio() for v in x]
    den=max(b for a,b in pairs)
    return den,[a*(den//b) for a,b in pairs]
def bounds(t,D=10**12):
    return [t.numerator*D//t.denominator,-(-t.numerator*D//t.denominator)]
def flow(B,A):
    total=lcm(sum(B),sum(A))
    b=[v*(total//sum(B)) for v in B]
    a=[v*(total//sum(A)) for v in A]
    left=b[:]; free=a[:]; moves=[]
    for j in range(500):
        for k in range(max(0,j-1),min(500,j+2)):
            w=min(left[j],free[k])
            if w:
                moves.append([j,k,w])
                left[j]-=w
                free[k]-=w
    S={i for i,v in enumerate(left) if v}
    while True:
        N={j for i in S for j in (i-1,i,i+1) if 0<=j<500}
        T=S|{i for i,j,w in moves if j in N}
        if S==T:break
        S=T
    lost=sum(b[i] for i in S)-sum(a[i] for i in N)
    assert lost==sum(left)==sum(free)
    return dict(denominator=total,flow=moves,source_cut=sorted(S),neighbors=sorted(N),lost=lost,
        lost_interval_1e12=bounds(F(lost,total)),TV_1e12=bounds(F(sum(abs(u-v) for u,v in zip(a,b)),2*total)))
def extract(m):
    d=load(m)
    nz=np.nonzero(d['pdf2D_M2M1'])
    db,bb=integer(d['pdf2D_M2M1'][nz])
    B=[0]*500
    for j,w in zip(nz[1],bb): B[int(j)]+=w
    da,A=integer(d['pdf_M1'])
    dx,X=integer(d['M1'])
    assert all(v>=0 for v in A+B)
    rec=dict(attribution=ATTR,file=check(m).name,sha256=FILES[m],bytes=check(m).stat().st_size,
        M1=[dx,X],pdf_M1=[da,A],sum_pdf2D_M2M1_over_M2=[db,B],
        joint_nonzero_row_column_numerator=[[int(i),int(j),w] for i,j,w in zip(*nz,bb)])
    save(m,rec)
    cert=flow(B,A)
    print(m,cert['TV_1e12'],cert['lost_interval_1e12'],min(cert['source_cut']),max(cert['source_cut']))
    save(m+'.matching',dict(attribution=ATTR,**cert))
    return [F(x,dx) for x in X],A,B
def tails(x):
    return [F(t,sum(x)) for t in reversed([0]+list(accumulate(x[::-1])))]
def main():
    all_data=[extract(m) for m in FILES]
    X,A,B=all_data[0]
    assert all(x==X for x,a,b in all_data)
    e=[X[0]]+[(a+b)/2 for a,b in zip(X,X[1:])]+[X[-1]]
    AT=[tails(a) for x,a,b in all_data]; BT=[tails(b) for x,a,b in all_data]
    def test(i):
        ab=[(v[i+1],u[i]) for u,v in zip(AT[1:],BT[1:])]
        g=min(b-a for b,a in ab); h=min(b for b,a in ab)-max(a for b,a in ab)
        r=F(0) if g<=0 else F(1) if h>=0 else g/(g-h)
        return g,h,r
    rows=[test(i) for i in range(500)]
    for j in range(3):
        best=max(range(500),key=lambda i:rows[i][j])
        print(j,best,float(e[best]),float(e[best+1]),list(map(float,rows[best])))
    # Each static mass threshold with an assumed rotation offset.
    scenarios={}
    for M in (195,200,205,208):
        for b in range(0,5):
            t=F(M+b,100); i=bisect_left(e,t)-1
            u=bisect_left(X,t)
            scenarios[str(M)+'+'+str(b)]=dict(cell=i,node_start=u,A=bounds(AT[0][u]),B=bounds(BT[0][u]),
                Amin=bounds(AT[0][i+1]),Amax=bounds(AT[0][i]),Bmin=bounds(BT[0][i+1]),Bmax=bounds(BT[0][i]),
                same=bounds(rows[i][0]),cross=bounds(rows[i][1]),critical=bounds(rows[i][2]))
    save('thresholds',dict(attribution=ATTR,scale=10**12,edges=list(map(str,e)),
         convention='Row i applies to edge[i] < t <= edge[i+1]. At or below edge[0] both tails are one. Above edge[500] both are zero.',
         columns=['same','cross','critical'],rows=[[bounds(v) for v in row] for row in rows],hundredths=scenarios))
    print(scenarios['208+0'])
    assert rows[237][0]>F(33013,10**6) and rows[237][2]>F(211811,10**6)
if __name__=='__main__':main()
