"""Bound the shortest compensated local change for a constant reference rate."""
from fractions import Fraction
import json
import math

from admit import DATA, HASH, HERE, check, digest, exp_minus, ln, root, table


RATIO = Fraction(67, 73)
PRECISION = 10**14


def reaches_reference(x):
    """Check the sign of 4 r − exp(−x)(1 + r + x)² with rational bounds."""
    lower, upper = exp_minus(x)
    factor = (1 + RATIO + x)**2
    if 4 * RATIO > upper * factor:
        return True
    if 4 * RATIO < lower * factor:
        return False
    raise ArithmeticError('The sign is unresolved at this precision.')


def outward(lower, upper, digits=12):
    scale = 10**digits
    def decimal(integer):
        units, remainder = divmod(integer, scale)
        return f'{units}.{remainder:0{digits}d}'
    return [decimal(math.floor(lower * scale)), decimal(math.ceil(upper * scale))]


def main():
    name = 'pantheon_plus.dat'
    check(digest(DATA / name) == HASH[name], 'Pantheon+ digest mismatch.')
    first = min(z for cal, z, *_ in table() if not cal and z > Fraction('.01'))
    left, right = PRECISION // 10, PRECISION
    check(Fraction(left, PRECISION) > ln(1 / RATIO)[1], 'The interval must start past the turning point.')
    check(not reaches_reference(Fraction(left, PRECISION)) and reaches_reference(Fraction(right, PRECISION)),
          'The endpoints must bracket the positive root.')
    while right - left > 1:
        mid = (left + right) // 2
        if reaches_reference(Fraction(mid, PRECISION)):
            right = mid
        else:
            left = mid
    xl, xu = Fraction(left, PRECISION), Fraction(right, PRECISION)
    # At the shortest width the upper envelope gives q_peak/q_ref = sqrt(r exp(x)).
    ql = root(RATIO / exp_minus(xl)[1])[0]
    qu = root(RATIO / exp_minus(xu)[0])[1]
    widths = ['0.01', str(float(first)), '0.023', '0.05', '0.10']
    result = dict(reference_H=67, endpoint_H=73, first_flow_redshift=str(float(first)),
                  minimum_K_times_width=outward(xl, xu, 14),
                  H_minimum_at_shortest_width=outward(67 / qu, 67 / ql),
                  minimum_K_by_width={v: outward(xl / Fraction(v), xu / Fraction(v)) for v in widths})
    (HERE / 'endpoint_bounds.json').write_text(json.dumps(result, indent=2) + '\n')
    print('Certified minimum K times width:', *result['minimum_K_times_width'])


if __name__ == '__main__':
    main()
