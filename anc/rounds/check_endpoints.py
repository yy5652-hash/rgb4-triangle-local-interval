"""Exact root enclosures and exact join comparisons for the pure phase diagram."""
from fractions import Fraction as F

from round11_certificate import Box, box, symmetric, target
from round26_bounds import sqrt_bounds
from round7_weights import KNOTS as COUPLED_KNOTS
from round8_nonlocal_small import DOMAIN as COUPLED_LEFT
from round14_certificate import KNOTS as THREE_COPY_KNOTS
from round15_weights import KNOTS as FOUR_COPY_KNOTS
from round17_slabs import SLABS


def local_crossing_sign(x):
    """At fixed x, isolate the a-root of G before testing t-1."""
    left, right = box('.4585870').lo, box('.4585877').hi
    for _ in range(135):
        mid = (left + right) // 2
        g, _, _ = symmetric(box(x), Box(mid, mid))
        if g.hi < 0:
            left = mid
        elif g.lo > 0:
            right = mid
        else:
            raise ArithmeticError('unresolved G sign')
    _, t, _ = symmetric(box(x), Box(left, right))
    one = box(1)
    assert t.hi < one.lo or t.lo > one.hi
    return -1 if t.hi < one.lo else 1


def into_r(z):
    return z*z/(1+z*z)


def emit(label, low, high, places):
    scale = 10**places
    head = (low*scale).__floor__()
    assert low > F(head, scale) and high < F(head + 1, scale)
    print(f'{label} between 0.{head:0{places}d} and 0.{head+1:0{places}d}')


def verify():
    xl = F('0.64493974881250702298706610522667875')
    xu = xl + F(1, 10**35)
    assert local_crossing_sign(xl) < 0 < local_crossing_sign(xu)
    local_lower, local_upper = into_r(xl), into_r(xu)
    emit('r_*', local_lower, local_upper, 25)
    emit('u_*', sqrt_bounds(1-local_upper)[0], sqrt_bounds(1-local_lower)[1], 17)

    zl = F(1015453, 1562500)
    R = into_r(zl)
    Y = 1-2*R
    C = (1-2*Y)/Y
    anchor = F(199999999, 200000000)*(2*zl/(1+zl*zl))**3

    def separation(r):
        x = 1-2*r
        kl, ku = sqrt_bounds(4*r*(1-r))
        al, au = sqrt_bounds(Y*x)
        return (kl**3-anchor-C*(x-Y)*(x+Y+au),
                ku**3-anchor-C*(x-Y)*(x+Y+al))

    hat_lower = F('0.2969415792117577350242485419041815834481302478954404786')
    hat_upper = hat_lower + F(1, 10**55)
    assert separation(hat_lower)[1] < 0 < separation(hat_upper)[0]
    emit('u_N', sqrt_bounds(1-hat_upper)[0], sqrt_bounds(1-hat_lower)[1], 17)

    assert 1-F('0.785') < F(121,562) < F(14493,50000)
    assert F(14493,50000) < F('0.28986818841090') < F(47,160)
    assert into_r(F('.644939739')) < F('0.29375901') < local_lower
    r0 = F(16641, 56641)
    assert F(47,160) < local_lower < local_upper < r0 < hat_lower < hat_upper < R < F(149,500)
    assert 1-F('.7504')**2 > F(5,12)
    assert 1-F('.8101')**2 < F(43,125)
    assert into_r(F(COUPLED_KNOTS[-1],100000)) >= F(1521,5000)
    assert COUPLED_LEFT[1] == F(COUPLED_KNOTS[0],100000)
    assert F(THREE_COPY_KNOTS[-1]) == COUPLED_LEFT[0]
    assert F(FOUR_COPY_KNOTS[-1]) == F(THREE_COPY_KNOTS[0])
    assert max(F(v) for _, v, *_ in SLABS) == F(FOUR_COPY_KNOTS[0])
    assert min(F(u) for u, *_ in SLABS) == F(6499,10000)
    assert zl < F(64989,100000) < F(6499,10000)
    print('PASS: closed local and nonlocal interval joins; r_* < r_0 < rhat_25')


if __name__ == '__main__':
    verify()
