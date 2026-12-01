"""Outward-rounded integer cover for the positive masses of the local model."""
from fractions import Fraction
from math import isqrt

S = 10**24


class Interval:
    def __init__(self, lo, hi):
        if lo > hi:
            raise ValueError("empty interval")
        self.lo = lo
        self.hi = hi

    def __add__(self, other):
        other = as_interval(other)
        return Interval(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        other = as_interval(other)
        return Interval(self.lo-other.hi, self.hi-other.lo)

    def __rsub__(self, other):
        return as_interval(other)-self

    def __mul__(self, other):
        other = as_interval(other)
        products = [a*b for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return Interval(min(products)//S, -(-max(products)//S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = as_interval(other)
        if other.lo <= 0:
            raise ValueError("positive denominator required")
        return self * Interval(S*S//other.hi, -(-S*S//other.lo))

    def sqrt(self):
        return Interval(isqrt(self.lo*S), isqrt(self.hi*S)+1)


def as_interval(value):
    if isinstance(value, Interval):
        return value
    f = Fraction(value)*S
    return Interval(f.numerator//f.denominator, -(-f.numerator//f.denominator))


def weights(r):
    a = as_interval(Fraction(917,2000))
    b = (r-a*a)/(2*a)
    c = 1-a-b
    q = r*(1-r)
    m = 2*r*r-r/2
    triple = 3*m-3*r*r+2*q*q.sqrt()
    w = triple/r
    y = (m-triple)/(a*b)
    z = (m-(a+b)*(a+b)*w)/(c*c)
    x = (r-c*z-(b+c)*y-(a+b)*w)/c
    t = 1-2*x-2*y-z-w
    return a,b,c,x,y,z,w,t


def main():
    left = as_interval(Fraction(47,160)).lo
    right = as_interval(Fraction(146879,500000)).hi
    cells = [(left,right)]
    accepted = 0
    lower = S
    while cells:
        lo, hi = cells.pop()
        least = min(w.lo for w in weights(Interval(lo,hi)))
        if least > 0:
            lower = min(lower, least)
            accepted += 1
        else:
            mid = (lo+hi)//2
            if mid <= lo or accepted+len(cells) > 100000:
                raise RuntimeError((lo,hi,least))
            cells.extend(((lo,mid),(mid,hi)))
    print(f'PASS {accepted} closed intervals, all listed masses >= {lower}/{S}')


if __name__ == '__main__':
    main()
