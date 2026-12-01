"""Independent high-precision source enumeration and six-qubit contraction."""
from decimal import Decimal as D, getcontext
from itertools import product
from math import prod

getcontext().prec = 100
ZERO, ONE = D(0), D(1)
OUTCOMES = tuple(product(range(4), repeat=3))
WIRES = tuple(bits for bits in product(range(2), repeat=6)
              if all(bits[i] != bits[j] for i, j in ((1, 2), (3, 4), (5, 0))))


def root(fun, lo, hi):
    flo, fhi = fun(lo), fun(hi)
    if flo == 0:
        return lo
    if fhi == 0:
        return hi
    assert flo*fhi < 0
    for _ in range(350):
        mid = (lo+hi)/2
        fm = fun(mid)
        if fm == 0 or mid in (lo, hi):
            return mid
        if fm*flo > 0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def order_weights(r):
    if r <= D('.25'):
        a = (1+(1-4*r).sqrt())/2
        return a, 1-a, ZERO
    a = (1+(1-3*r).sqrt())/3
    return a, a, 1-2*a


def class_weights(r, case):
    ordered = order_weights(r)
    b = prod(ordered)
    c = 3*r*r-2*(r*(1-r)).sqrt()**3-3*b
    s = (4*r*r-2*b-c)/r
    if case == 'PRL endpoint':
        assert abs(c) < D('1e-95')
        c = ZERO
    if case == 'order cutoff':
        assert abs(s-1) < D('1e-95')
        s = ONE

    def polynomial(z):
        return ((z-s)*z+r/2)*z-c/6

    brackets = (ZERO, ONE/12, ONE/4, ONE)
    active = tuple(root(polynomial, lo, hi) for lo, hi in zip(brackets, brackets[1:]))
    weights = (1-s, *active, *ordered)
    assert min(weights) >= 0 and abs(sum(weights)-2) < D('1e-95')
    return tuple(w/2 for w in weights)


def classical(weights):
    def response(left, right):
        if left < 4 and right >= 4:
            return 0
        if left >= 4 and right < 4:
            return 3
        if left < 4:
            return 2 if left and right and left != right else 1
        return 1 if left < right else 2

    result = dict.fromkeys(OUTCOMES, ZERO)
    for x, y, z in product(range(len(weights)), repeat=3):
        outputs = response(z, x), response(x, y), response(y, z)
        result[outputs] += weights[x]*weights[y]*weights[z]
    return result


def born(r):
    u, v = (1-r).sqrt(), r.sqrt()
    bras = ((1, 0, 0, 0), (0, u, v, 0), (0, v, -u, 0), (0, 0, 0, 1))
    result = {}
    for outputs in OUTCOMES:
        amplitude = sum(prod(bras[o][2*bits[2*i]+bits[2*i+1]] for i, o in enumerate(outputs))
                        for bits in WIRES)
        result[outputs] = D(amplitude)**2/8
    return result


def main():
    r0 = 1-root(lambda x: 4*x**3+9*x-9, D('.78'), D('.79'))

    def boundary(r):
        q = r*(1-r)
        return q*(1-2*q.sqrt())-prod(order_weights(r))

    beta = root(boundary, D('.28'), D('.30'))
    cases = [('PRL endpoint', r0), ('lower branch', D(5)/22), ('branch change', D('.25')),
             ('upper branch', D('.28')), ('order cutoff', beta)]
    for label, r in cases:
        observed = classical(class_weights(r, label))
        target = born(r)
        assert abs(sum(observed.values())-1) < D('1e-95')
        assert abs(sum(target.values())-1) < D('1e-95')
        residual = max(abs(observed[o]-target[o]) for o in OUTCOMES)
        assert residual < D('1e-95')
        support = {o for o in OUTCOMES if target[o] > 0}
        assert support == {o for o in OUTCOMES if observed[o] > 0} and len(support) == 20
        print(f'{label:14}  64/64  max absolute error {residual:.1E}')


if __name__ == '__main__':
    main()
