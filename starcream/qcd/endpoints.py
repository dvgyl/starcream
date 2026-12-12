"""Check the sharp two-endpoint pressure integral with exact rational powers."""

from fractions import Fraction as F

from .eos import HIGH, MU_H, N_L

LOW = {"soft": (966,F("2.163")), "stiff": (978,F("3.542"))}


def greater_power_ratio(x, y, exp):
    """Decide x**exp > y for positive rationals x, exp and positive y."""
    if y <= 0:
        return True
    a,b = exp.numerator,exp.denominator
    return (pow(x.numerator,a)*pow(y.denominator,b)
            > pow(x.denominator,a)*pow(y.numerator,b))


def discrepancy(branch,scale,cap,margin):
    """Decide whether every predicted pressure rise misses by more than margin."""
    mu,p = LOW[branch]
    n_h,p_h = HIGH[scale]
    k = 1/F(cap)+1
    r = F(MU_H,mu)
    target = p_h-p
    # I_low > target + margin.
    if greater_power_ratio(r,1+k*(target+margin)/(N_L*mu),k):
        return True
    # I_high < target - margin iff r**(-k) exceeds the right hand side.
    return greater_power_ratio(1/r,1-k*(target-margin)/(n_h*MU_H),k)


def arb_thresholds():
    from flint import arb, ctx
    ctx.prec = 160
    def ball(x):
        q = F(x)
        return arb(q.numerator)/q.denominator
    result = {}
    for branch,(mu,p) in LOW.items():
        for scale,(n_h,p_h) in HIGH.items():
            r = ball(MU_H)/mu
            target = ball(p_h-p)
            lo,hi = F(1,4),F(1,3)
            def test(s):
                k = 1/ball(s)+1
                a = ball(N_L*mu)*(r**k-1)/k
                b = ball(n_h*MU_H)*(1-r**(-k))/k
                if a>target or b<target:
                    return False
                if a<target and target<b:
                    return True
                raise ArithmeticError("The endpoint comparison is unresolved.")
            if test(lo) or not test(hi):
                raise ArithmeticError("The threshold bracket is invalid.")
            for _ in range(43):
                mid = (lo+hi)/2
                if test(mid):
                    hi = mid
                else:
                    lo = mid
            result[f"{branch}_X{scale}"] = [str(lo),str(hi)]
    return result
