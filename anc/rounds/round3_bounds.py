"""Exact rational interval proof of positivity for the round 3 model."""
from fractions import Fraction as Q
from math import isqrt


class Bounds:
    """Endpoints are integers in units of 10^-65. Operations round outwards."""
    scale = 10**65

    def __init__(self, low, high):
        assert low <= high
        self.low, self.high = low, high

    @classmethod
    def rational(cls, low, high=None):
        high = low if high is None else high
        return cls(low * cls.scale // 1, -(-high * cls.scale // 1))

    def __add__(self, other):
        return Bounds(self.low + other.low, self.high + other.high)

    def __sub__(self, other):
        return Bounds(self.low - other.high, self.high - other.low)

    def __mul__(self, other):
        products = [a*b for a in (self.low, self.high)
                    for b in (other.low, other.high)]
        return Bounds(min(products) // self.scale, -(-max(products) // self.scale))

    def __truediv__(self, other):
        assert other.low > 0
        reciprocal = Bounds(self.scale**2 // other.high,
                            -(-self.scale**2 // other.low))
        return self * reciprocal

    def sqrt(self):
        assert self.low >= 0
        return Bounds(isqrt(self.low*self.scale), isqrt(self.high*self.scale)+1)


def parameters(r):
    one, two, three = (Bounds.rational(i) for i in (1, 2, 3))
    a = two*r - Bounds.rational(Q(13, 100))
    b = (r-a*a)/(two*a)
    c = one-a-b
    m = two*r*r - r/two
    q = r*(one-r)
    target = three*r*r - two*q*q.sqrt()
    w = (three*m-target)/r
    y = (m-r*w)/(a*b)
    z = (m-(a+b)*(a+b)*w)/(c*c)
    x = (r-c*z-(b+c)*y-(a+b)*w)/c
    t = one-two*x-two*y-z-w
    return a, b, c, x, y, z, w, t


def certify():
    start, stop = Q(14493, 50000), Q(47, 160)
    pending = [(start, stop)]
    minima = [Bounds.scale]*8
    leaves = 0
    while pending:
        left, right = pending.pop()
        lower = [value.low for value in parameters(Bounds.rational(left, right))]
        if min(lower) <= 0:
            assert right-left > Q(1, 10**10), (left, right)
            middle = (left+right)/2
            pending.extend(((left, middle), (middle, right)))
            continue
        minima = list(map(min, minima, lower))
        leaves += 1
    print('closed interval', start, stop, 'certified leaves', leaves)
    print('lower bounds (millionths), a b c x y z w t:',
          *(v*10**6//Bounds.scale for v in minima))
    u = Bounds.rational(1-stop).sqrt()
    print('u endpoint lies between consecutive multiples of 10^-60 starting at',
          u.low*10**60//Bounds.scale)
    assert u.low*10**60//Bounds.scale == u.high*10**60//Bounds.scale


if __name__ == '__main__':
    certify()
