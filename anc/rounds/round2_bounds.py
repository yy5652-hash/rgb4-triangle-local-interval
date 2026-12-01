"""Exact rational bounds for the ordered-label bridge and oriented obstruction."""
from fractions import Fraction as Q
from math import isqrt


SCALE = 10**90


def sqrt_bounds(x):
    k = isqrt(x.numerator * SCALE**2 // x.denominator)
    return Q(k, SCALE), Q(k + 1, SCALE)


def enclose(r):
    q = r * (1 - r)
    w_lo, w_hi = sqrt_bounds(q)
    h_lo, h_hi = q * w_lo, q * w_hi
    if r <= Q(1, 4):
        b_lo = b_hi = Q(0)
    else:
        # B = (9r - 2 - 2(1-3r)^(3/2))/27.
        d = 1 - 3*r
        d_lo, d_hi = sqrt_bounds(d)
        b_lo = (9*r - 2 - 2*d*d_hi) / 27
        b_hi = (9*r - 2 - 2*d*d_lo) / 27
    return {
        'C': (3*r*r - 2*h_hi - 3*b_hi, 3*r*r - 2*h_lo - 3*b_lo),
        's': (r + (2*h_lo + b_lo)/r, r + (2*h_hi + b_hi)/r),
        'D-B': (q - 2*h_hi - b_hi, q - 2*h_lo - b_lo),
        'oriented_gap': (6*b_lo - 3*r + 8*h_lo, 6*b_hi - 3*r + 8*h_hi),
    }


def main():
    def g(x):
        return 4*x**3 + 9*x - 9

    assert g(1-Q('.215')) < 0 < g(1-Q('.214'))
    assert enclose(Q('.214'))['s'][0] > Q('.85')
    assert enclose(Q('.24'))['C'][1] < Q('.0171')
    quarter = enclose(Q('0.25'))
    assert quarter['C'][1] < Q('.0252') and quarter['s'][1] < Q('.90')
    assert enclose(Q('.26'))['s'][1] < Q('.94')
    assert enclose(Q('.29'))['C'][0] > Q('.008')
    # Bounds for F(1/12) over the four *intervals*, using monotonicity.
    z = Q(1, 12)
    for lower_r, upper_s, upper_c in [
        ('.214', '.90', '.0171'), ('.24', '.90', '.0252'),
        ('.25', '.94', '.0252'), ('.26', '1', '.0252'),
    ]:
        assert z**3 - Q(upper_s)*z*z + Q(lower_r)*z/2 - Q(upper_c)/6 > 0
    z = Q(1, 4)
    assert z**3 - Q('.85')*z*z + Q('.29')*z/2 < 0
    # Derivative estimates for C and s used in the proof.
    assert 6*Q('.214') > 3*(1-2*Q('.214'))/2
    assert sqrt_bounds(Q('.25')*Q('.75'))[0] > Q('.43')
    assert (1+sqrt_bounds(1-3*Q('.29'))[0])/3 > Q('.45')
    assert 6*Q('.29') - 3*Q('.42')*Q('.43') - 3*Q('.45') < 0
    assert 1-Q('.16')*2 > 0

    left, right = Q('.289868'), Q('.289869')
    assert enclose(left)['D-B'][0] > 0 > enclose(right)['D-B'][1]
    for _ in range(195):
        mid = (left+right)/2
        low, high = enclose(mid)['D-B']
        if low > 0:
            left = mid
        else:
            assert high < 0
            right = mid
    u_lo = sqrt_bounds(1-right)[0]
    u_hi = sqrt_bounds(1-left)[1]
    places = 60
    trunc = 10**places
    k = (u_lo.numerator*trunc)//u_lo.denominator
    assert Q(k, trunc) <= u_lo <= u_hi < Q(k+1, trunc)
    print(f'u_beta in [{k}/{trunc}, {k+1}/{trunc}]')

    assert enclose(Q('.294'))['oriented_gap'][0] > 0
    assert -1 + 12*Q(1, 3)*Q('.43') > 0
    assert 8*Q(1, 3)-5+8*Q(2, 3)*sqrt_bounds(Q(2, 9))[0] > 0
    print('Exact rational bounds passed for the continuum proof and the oriented obstruction.')


if __name__ == '__main__':
    main()
