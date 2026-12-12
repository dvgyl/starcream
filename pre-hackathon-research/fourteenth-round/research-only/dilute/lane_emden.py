"""Bound the first zero and the limiting mass for the index-three comparison."""
from fractions import Fraction as F
from math import isqrt
import json

if not __debug__:
    raise RuntimeError("Enable the interval checks.")

# All interval endpoints are integers in units of 1/D.
D = 10**62
N = 60
STEP = 32
assert D % STEP == 0
ZERO = (0, 0)
ONE = (D, D)


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def neg(a):
    return -a[1], -a[0]


def mul(a, b):
    ends = [x*y for x in a for y in b]
    return min(ends)//D, -(-max(ends)//D)


def ratio(a, n, d):
    assert n >= 0 and d > 0
    return a[0]*n//d, -((-a[1])*n//d)


def wide(a, cost):
    return a[0]-cost, a[1]+cost


def conv(a, b, k):
    lo, hi = 0, 0
    for j in range(k+1):
        l, h = mul(a[j], b[k-j])
        lo += l
        hi += h
    return lo, hi


def initial():
    # Coefficients of theta in x squared. Their absolute values are at most 6^(-j).
    a, square = [ONE], []
    count = 76
    for j in range(count-1):
        square.append(conv(a, a, j))
        a.append(neg(ratio(conv(square, a, j), 1, (2*j+2)*(2*j+3))))
    value = derivative = ZERO
    for j, coef in enumerate(a):
        value = add(value, coef)
        derivative = add(derivative, ratio(coef, 2*j, 1))
    # The derivative tail at x=1 is (2*count + 2/5) times the value tail bound.
    rem = ratio(ONE, 6, 5*6**count)[1]
    return wide(value, rem), wide(derivative, (2*count+1)*rem)


def taylor(i, theta, speed):
    # The complex Picard bound on |x-i/STEP| <= 1/8 is given in the note.
    assert i >= STEP and max(map(abs, theta))*10 <= 9*D
    assert 2*max(map(abs, speed)) <= D
    a, b, square, quot = [theta], [speed], [], ZERO
    for j in range(N-1):
        square.append(conv(a, a, j))
        triple = conv(square, a, j)
        quot = ratio(add(b[j], neg(quot)), STEP, i)
        a.append(ratio(b[j], 1, j+1))
        b.append(neg(ratio(add(triple, add(quot, quot)), 1, j+1)))
    return a, b


# The geometric tail bound works for both components.
REMAINDER = ratio(ONE, 6*8**N*STEP, 5*STEP**N*(STEP-8))[1]


def at(poly, h):
    assert 0 <= h[0] <= h[1] <= D//STEP
    v = ZERO
    for coeff in reversed(poly):
        v = add(coeff, mul(h, v))
    return wide(v, REMAINDER)


def first_zero():
    theta, speed = initial()
    nodes = []
    for i in range(STEP, 7*STEP):
        assert theta[0] > 0 and speed[1] < 0
        nodes.append((F(i, STEP), F(theta[0], D), F(theta[1], D),
                      F(-speed[1], D), F(-speed[0], D)))
        a, b = taylor(i, theta, speed)
        full = (0, D//STEP)
        assert at(b, full)[1] < 0
        step = (full[1], full[1])
        theta, speed = at(a, step), at(b, step)
        if theta[1] < 0:
            l, h = full
            while (h-l)*10**24 > D:
                m = (l+h)//2
                low, high = at(a, (m, m))
                assert high < 0 or low > 0
                if high < 0:
                    h = m
                else:
                    l = m
            assert at(a, (l, l))[0] > 0 > at(a, (h, h))[1]
            x0, x1 = F(i, STEP)+F(l, D), F(i, STEP)+F(h, D)
            left, right = at(b, (l, h))
            return x0, x1, -x0*x0*F(right, D), -x1*x1*F(left, D), nodes
    raise RuntimeError("The first zero was not enclosed.")


def atan(z):
    s = sum((-1)**j*F(1, z)**(2*j+1)/(2*j+1) for j in range(60))
    return s, s+F(1, 121*z**121)


def root(v, n):
    assert n in (2, 3) and v > 0
    unit = 10**32
    z = v.numerator*unit**n//v.denominator
    if n == 2:
        l = isqrt(z)
    else:
        l = 0
        h = 1 << (z.bit_length()//3+2)
        while h-l > 1:
            m = (l+h)//2
            if m**3 <= z:
                l = m
            else:
                h = m
    assert F(l, unit)**n <= v < F(l+1, unit)**n
    return F(l, unit), F(l+1, unit)


def bound(a, b, decimals=18):
    assert 0 < a <= b
    return [a*10**decimals//1, -(-b*10**decimals//1)]


def main():
    l, h, m, M, nodes = first_zero()
    assert F("6.89") < l < h < F("6.90")
    assert F("2.01") < m < M < F("2.02")
    assert 3*h**3 < 128*m**3
    rho0, rho1 = 64*m*m, 64*M*M
    assert F("260.6896") < rho0 < rho1 < F("260.69")
    # Lower sum for the average of t^(2/3) under -d(theta^4).
    # Omit the positive contribution before x=1.
    moment = F(0)
    for i, (x, thlo, thhi, vlo, vhi) in enumerate(nodes):
        nxt = nodes[i+1][2] if i+1 < len(nodes) else F(0)
        t = x*x*vlo/M
        assert 0 < t <= 1 and thlo > nxt
        moment += root(t*t, 3)[0]*(thlo**4-nxt**4)
    assert 0 < moment < 1
    c0, c1 = atan(5)
    e0, e1 = atan(239)
    pi0, pi1 = 16*c0-4*e1, 16*c1-4*e0
    light = 299792458
    K = F("6.67430e-11")*F("1.602176634e38")/light**4
    solar = F("1.3271244e20")/(1000*light**2)
    k = F(".008")
    assert F(".05")**3 <= F("1.5")*165*k**3
    assert 27 < k**3*165**4
    mass0 = root(rho0*k**3/(4*pi1*K), 2)[0]/solar
    mass1 = root(rho1*k**3/(4*pi0*K), 2)[1]/solar
    assert F("1.918249175999") < mass0 < mass1 < F("1.918250647672")
    cuts = {}
    for field in ["1.95", "1.995", "2", "2.075", "2.08"]:
        mass = F(field)*solar
        low = root(4*pi0*K*mass**2/rho1, 3)[0]
        high = root(4*pi1*K*mass**2/rho0, 3)[1]
        r0 = root(mass*l**3/(4*pi1*K*165*M), 3)[0]
        r1 = root(mass*h**3/(4*pi0*K*165*m), 3)[1]
        cuts[field] = dict(kappa=bound(low, high), radius_km=bound(r0, r1))
    doc = dict(
        denominator=10**18, centre_terms=76, terms=N, step_denominator=STEP,
        fixed_point_denominator=str(D), steps=len(nodes),
        first_zero=bound(l, h), mass_constant=bound(m, M),
        limiting_coefficient=bound(rho0, rho1), limiting_solar_mass_at_008=bound(mass0, mass1),
        moment_lower=moment*10**18//1, critical_values=cuts)
    print(json.dumps(doc, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
