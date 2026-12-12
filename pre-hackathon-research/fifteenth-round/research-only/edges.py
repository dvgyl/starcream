"""Finite supports for positive response weights. Redshifts use units of 10^-6."""
from bisect import bisect_left, bisect_right
from fractions import Fraction as F


def index(z,x,d):
    """Use a right limit for an upper bound and a left limit for a lower bound."""
    return bisect_left(z,x)-1 if d else bisect_right(z,x)


def atom(z,x,d):
    """Evaluate at x itself. A node at x has a fixed value."""
    return bisect_right(z,x)-1 if d else bisect_left(z,x)


def choices(z,centers,h,bias=0,mode='mean'):
    assert type(h)==type(bias)==int and 0<=bias<=h<=60000
    assert mode in ('mean','symmetric') and (not bias or mode=='mean')
    assert len(centers)==6 and z[0]<centers[0]-h
    assert all(any(a+h<x<b-h for x in z) for a,b in zip(centers,centers[1:]))
    assert centers[-2]+h<z[-1]<centers[-1]-h
    out=[]
    for j,c in enumerate(centers):
        if j==5:
            out.append([[()],[ (len(z)-1,len(z)-1,F(1),0,0) ]])
            continue
        pair=[]
        for d in (0,1):
            A=[]
            if mode=='symmetric':
                cuts=sorted({0,h}|{abs(x-c) for x in z if abs(x-c)<h})
                radii=[F(a+b,2) for a,b in zip(cuts,cuts[1:])]+cuts
                for r in radii:
                    i=atom(z,c-r,d)
                    k=atom(z,c+r,d)
                    A.append((i,k,F(1,2),-r,r))
            elif h==bias:
                m=h*(1-2*d)
                i=atom(z,c+m,d)
                A.append((i,i,F(d),m,m))
            else:
                m=bias*(1-2*d)
                i=index(z,c+m,d)
                A.append((i,i,F(d),m,m))
                # A strict pair p < m < q. An upper edge uses cell starts.
                # A lower edge uses cell ends. The two centre limits are above.
                offsets=[x-c for x in z if abs(x-c)<h]+[h if d else -h]
                for p in sorted(x for x in offsets if x<m):
                    for q in sorted(x for x in offsets if x>m):
                        i=index(z,c+p,d)
                        k=index(z,c+q,d)
                        assert 0<=i<=k<len(z)
                        A.append((i,k,F(m-p,q-p),p,q))
            # If two radii give the same support, either one gives the same edge.
            memo={}
            for e in A: memo.setdefault(e[:3],e)
            pair.append(list(memo.values()))
        out.append(pair)
    return out


def blend(e):
    if not e:return {}
    i,k,a=e[:3]
    if i==k:return {i:F(1)}
    assert i<k and 0<a<1
    return {i:1-a,k:a}


def envelope(A,d):
    """Bound all blends in A by stochastic order."""
    if len(A)==1:return A[0]
    f=min if d else max
    return tuple(f(e[col] for e in A) for col in range(3))


def partition(E,cut):
    assert type(cut)==list and len(cut)==4 and all(type(v)==int for v in cut)
    j,d,col,v=cut
    assert 0<=j<6 and d in (0,1) and col in (0,1)
    groups=[[],[]]
    for e in E[j][d]:
        groups[int(e[col]>v)].append(e)
    assert all(groups)
    for A in groups:
        child=[p.copy() for p in E]
        child[j][d]=A
        yield child
