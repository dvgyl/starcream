"""Replay the enclosures with Python integers on a fixed dyadic grid."""

from fractions import Fraction
from functools import cache
from math import isqrt

BITS = 256
S = 1 << BITS


def bounds(lo, hi):
    result = object.__new__(Interval)
    result.lo, result.hi = lo, hi
    return result


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


def product(a, b):
    l,h,r,t = a.lo,a.hi,b.lo,b.hi
    if l >= 0:
        if r >= 0:
            return l*r,h*t
        if t <= 0:
            return h*r,l*t
        return h*r,h*t
    if h <= 0:
        if r >= 0:
            return l*t,h*r
        if t <= 0:
            return h*t,l*r
        return l*t,l*r
    if r >= 0:
        return l*t,h*t
    if t <= 0:
        return h*r,l*r
    return min(l*t,h*r),max(l*r,h*t)


class Interval:
    __slots__ = ("lo","hi")

    def __init__(self, mid=0, rad=0):
        if isinstance(mid, Interval):
            self.lo,self.hi = mid.lo,mid.hi
        else:
            if type(mid) is not int:
                raise TypeError("Supply an integer or an interval.")
            self.lo = self.hi = mid*S
        if isinstance(rad, Interval):
            if rad.lo < 0:
                raise ValueError("A radius must be nonnegative.")
            self.lo -= rad.hi
            self.hi += rad.hi
        elif rad:
            raise ValueError("Use an interval for a nonzero radius.")

    def __repr__(self):
        return f"[{Fraction(self.lo,S)}, {Fraction(self.hi,S)}]"

    def __add__(self, other):
        if isinstance(other, Series):
            return NotImplemented
        b = interval(other)
        return bounds(self.lo+b.lo,self.hi+b.hi)

    __radd__ = __add__

    def __neg__(self):
        return bounds(-self.hi,-self.lo)

    def __sub__(self, other):
        if isinstance(other, Series):
            return NotImplemented
        b = interval(other)
        return bounds(self.lo-b.hi,self.hi-b.lo)

    def __rsub__(self, other):
        return interval(other)-self

    def __mul__(self, other):
        if isinstance(other, Series):
            return NotImplemented
        if type(other) is int:
            l,h = self.lo*other,self.hi*other
            return bounds(min(l,h),max(l,h))
        lo,hi = product(self,other)
        return bounds(lo >> BITS,-((-hi) >> BITS))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, Series):
            return NotImplemented
        if type(other) is int and other > 0:
            return bounds(self.lo//other,-((-self.hi)//other))
        b = interval(other)
        if b.hi < 0:
            return (-self)/(-b)
        if b.lo <= 0:
            raise ZeroDivisionError("An interval divisor contains zero.")
        dl = b.hi if self.lo >= 0 else b.lo
        dh = b.lo if self.hi >= 0 else b.hi
        return bounds((self.lo << BITS)//dl,-((-self.hi << BITS)//dh))

    def __rtruediv__(self, other):
        return interval(other)/self

    def __pow__(self, n):
        if type(n) is not int or n < 0:
            raise ValueError("Use a nonnegative integer exponent.")
        result, power = ONE, self
        while n:
            if n & 1:
                result *= power
            power *= power
            n >>= 1
        return result

    def __abs__(self):
        return bounds(0 if self.lo<=0<=self.hi else min(abs(self.lo),abs(self.hi)),
                      max(abs(self.lo),abs(self.hi)))

    def __lt__(self, other):
        return self.hi < interval(other).lo

    def __gt__(self, other):
        return self.lo > interval(other).hi

    def mid(self):
        v = (self.lo+self.hi)//2
        return bounds(v,v)

    def rad(self):
        v = (self.hi-self.lo+1)//2
        return bounds(v,v)

    def abs_upper(self):
        v = max(abs(self.lo),abs(self.hi))
        return bounds(v,v)

    def union(self, other):
        return bounds(min(self.lo,other.lo),max(self.hi,other.hi))

    def contains_interior(self, other):
        return self.lo < other.lo and self.hi > other.hi

    def is_finite(self):
        return True

    def sqrt(self):
        if self.lo < 0:
            raise ValueError("The square root needs a nonnegative interval.")
        l,h = isqrt(self.lo*S),isqrt(self.hi*S)
        return bounds(l,h+int(h*h!=self.hi*S))

    def log(self):
        if not 0 < self.lo <= self.hi < S:
            raise ValueError("The surface logarithm needs an interval inside (0,1).")
        u = (1-self)/(1+self)
        term,sq,total = u,u*u,ZERO
        for k in range(112):
            total += term/(2*k+1)
            term *= sq
        return -2*(total+bounds(0,(term/(225*(1-sq))).hi))

    @staticmethod
    @cache
    def pi():
        def atan_inv(n):
            x = ONE/n
            total,term = ZERO,x
            for k in range(70):
                total += term/(2*k+1)
                term *= -x*x
            return total+ZERO.union(term/141)
        return 16*atan_inv(5)-4*atan_inv(239)


ZERO = Interval(0)
ONE = Interval(1)


class Series:
    """Evaluate normalized Taylor coefficients as the ODE recurrence needs them."""

    __slots__ = ("values","op","left","right")

    def __init__(self, values, prec=None):
        self.values = [interval(v) for v in values]
        self.op = "leaf"

    def __setitem__(self, index, value):
        if self.op != "leaf":
            raise TypeError("Only input coefficients can change.")
        if index >= len(self.values):
            self.values.extend([ZERO]*(index+1-len(self.values)))
        self.values[index] = value

    def __getitem__(self, n):
        if self.op == "leaf":
            return self.values[n] if n < len(self.values) else ZERO
        while n >= len(self.values):
            i = len(self.values)
            a,b = self.left,self.right
            if self.op == "+":
                v = a[i]+b[i]
            elif self.op == "-":
                v = a[i]-b[i]
            elif self.op == "scale":
                v = a[i]*b
            elif self.op == "*":
                v = convolution(a,b,i,0)
            else:
                v = (a[i]-convolution(b,self,i,1))/b[0]
            self.values.append(v)
        return self.values[n]

    def binary(self, op, other):
        node = Series([])
        node.op,node.left,node.right = op,self,other
        return node

    def __add__(self, other):
        return self.binary("+",series(other))

    __radd__ = __add__

    def __sub__(self, other):
        return self.binary("-",series(other))

    def __rsub__(self, other):
        return series(other)-self

    def __neg__(self):
        return self.binary("scale",-1)

    def __mul__(self, other):
        if isinstance(other,Series):
            return self.binary("*",other)
        return self.binary("scale",other)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other,Series):
            return self.binary("/",other)
        return self*(ONE/other)

    def __rtruediv__(self, other):
        return series(other)/self

    def __pow__(self,n):
        if n!=2:
            raise ValueError("The TOV field uses only a square.")
        return self*self


def series(x):
    return x if isinstance(x,Series) else Series([x])


def convolution(a,b,n,first):
    lo = hi = 0
    last = n if a.op!="leaf" else min(n,len(a.values)-1)
    if b.op=="leaf":
        first = max(first,n-len(b.values)+1)
    for j in range(first,last+1):
        l,h = product(a[j],b[n-j])
        lo += l
        hi += h
    return bounds(lo >> BITS,-((-hi) >> BITS))
