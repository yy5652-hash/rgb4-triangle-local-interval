"""Exact scalar certificates for the direction-conditioned conversion and source cuts."""
from decimal import Decimal, localcontext
from fractions import Fraction as F


z = F(1015453, 1562500)
R = z*z/(1+z*z)
Y = 1-2*R
r0 = F(16641, 56641)
x0 = 1-2*r0
pure0 = (2*F(25800, 56641))**3
threshold = F(199999999, 200000000)*(2*z/(1+z*z))**3
C = (1-2*Y)/Y


def upper(r):
    """Coarser cap used for this replay and the equal-retention cutoff."""
    x = 1-2*r
    return threshold+3*C*x*(x-Y)


def root_bounds(left, right, sign, digits=55):
    """Isolate a sign change between consecutive decimal-grid points."""
    scale = 10**digits
    lo, hi = int(left*scale), int(right*scale)+1
    assert sign(F(lo, scale)) < 0 < sign(F(hi, scale))
    while hi-lo > 1:
        mid = (lo+hi)//2
        if sign(F(mid, scale)) > 0:
            hi = mid
        else:
            lo = mid
    assert sign(F(lo, scale)) < 0 < sign(F(hi, scale))
    return F(lo, scale), F(hi, scale)


def endpoint_sign(r):
    return (4*r*(1-r))**3-upper(r)**2


def fmt(q):
    with localcontext() as ctx:
        ctx.prec = 70
        return str(Decimal(q.numerator)/Decimal(q.denominator))


def main():
    assert 0 < r0 < R < F(1, 2) and 4*x0*x0 < 2*Y and C > 0
    assert all(upper(r) > 0 for r in (r0, R))
    low, high = root_bounds(r0, R, endpoint_sign)
    old_low = F('0.2969415793515269858757362512622306890648639249881158290')
    assert old_low-high > F(1397, 10**13)
    u_lo = F('0.8384857904510023739945010014691664587710766557409235229')
    assert u_lo**2 < 1-high < 1-low < (u_lo+F(1, 10**55))**2
    print('coarser transport crossing in r:', fmt(low), fmt(high))
    print('coarser transport crossing in u:', fmt(u_lo), fmt(u_lo+F(1, 10**55)))

    # Margins fit as rational products even at the nonphysical intact coefficient.
    K1 = 4*x0*r0*r0
    K2 = 2*r0
    U = upper(r0)
    product_min = (pure0-K2)/(U-K2)
    assert 0 < K1 < K2 < pure0 < U
    assert product_min > F('0.94059195457450861192508852664737301717992494946209')

    def retained_sign(t):
        return U*t**3 + 3*K2*t*t*(1-t) + 3*K1*t*(1-t)**2 - pure0

    left, right = root_bounds(F(0), F(1), retained_sign)
    print('sharp path and one-edge visibility', fmt(K2/pure0), fmt(K1/pure0))
    print('intact visibility ceiling (strict)', fmt(U/pure0))
    print('three-source retention product (strict)', fmt(product_min))
    print('equal-retention necessary cutoff in', fmt(left), fmt(right))

    # Check the explicit path tables on both branches, including their seam.
    for r in [F(n, 128) for n in range(65)]+[r0]:
        v = min(2*r*r, r/2)
        w = 2*r*r-v
        plus = (r-2*v, v, v, F(0))
        minus = (r-w, F(0), F(0), w)
        masses = ((1-r)**2, r*(1-r), r*(1-r), r*r)
        for law in (plus, minus):
            assert sum(law) == r and all(0 <= n <= p for n,p in zip(law,masses))
        assert plus[1]+plus[3]+minus[1]+minus[3] == 2*r*r
        assert 4*(plus[1]-minus[1]) == min(8*r*r,2*r)
    print('66 rational path constructions passed')


if __name__ == '__main__':
    main()
