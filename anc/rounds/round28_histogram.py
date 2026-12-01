"""Closed-strip interval certificates and a direct referee-point enumeration."""

from fractions import Fraction as F
from itertools import product
from math import isqrt


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi

    def __add__(self, other):
        other = interval(other)
        return Interval(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return interval(other) + (-self)

    def __mul__(self, other):
        other = interval(other)
        ends = [a*b for a,b in product((self.lo,self.hi),(other.lo,other.hi))]
        return Interval(min(ends), max(ends))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        assert other.lo > 0
        return self * Interval(1/other.hi, 1/other.lo)

    def sqrt(self):
        den = 10**80
        def floor_root(x):
            return isqrt(x.numerator*den**2//x.denominator)
        return Interval(F(floor_root(self.lo),den), F(floor_root(self.hi)+1,den))


def interval(x):
    return x if isinstance(x,Interval) else Interval(x)


def pieces(lo, hi, count):
    step = (hi-lo)/count
    return [Interval(lo+i*step,lo+(i+1)*step) for i in range(count)]


def continuum():
    eta = F(1,20000)
    nearby = Interval(-eta,eta)
    vis = pieces(F(999,1000),F(1),8)
    count = 0
    for r in pieces(F(47,160),F(297,1000),256):
        x, y = r.sqrt(), 1-r.sqrt()
        t = r*(1-r)
        for nu in vis:
            h = 2*nu*t*t.sqrt()
            s = t-h
            d = s+nearby
            n = 3*r*r-F(3,2)*r+h+nearby
            g = n/r
            k = 3*d/(y*y)
            b = (r-x*g)/y
            none = 1+(2*x/y-1)*g-2*r/y+k
            assert min(z.lo for z in (d,g,k,b-k,none)) > 0
            count += 1
    print(count, "closed boxes: all perturbed source weights strictly positive")

    tv = F(1,100)
    for lo,hi,m,c in ((F(47,160),F(37,125),F(227,800),F(93,2000)),
                      (F(37,125),F(149,500),F(143,500),F(6,125))):
        for r in pieces(lo,hi,32):
            t = r*(1-r)
            H = 3*r*r-2*F(999,1000)*t*t.sqrt()
            assert r.lo-tv >= m
            assert H.hi/2+tv < c
    print("64 closed boxes: one-percent TV bounds for the full strip")


def enumerate_point():
    # Recover the stationary marginals from the eight prescribed exact cells.
    cells = [68522499325442,90711374337279,90711374337279,6710982480000,
             90711374337279,6710982480000,6710982480000,2642068988163]
    target = [F(a,363431638765442) for a in cells]
    r = sum(target[4:])
    x = Interval(r).sqrt()
    y = 1-x
    common = Interval(target[7])/r
    both = Interval(sum(target[i] for i in (3,5,6)))/(y*y)
    one_side = (r-x*common)/y-both
    modes = (common,both,one_side,one_side,1-common-both-2*one_side)
    assert min(m.lo for m in modes)>0
    law = [Interval(0) for _ in range(8)]
    for i,j,m in product(range(2),range(2),range(5)):
        responses = ((i,j),(1-i,1-j),(1-i,0),(0,1-j),(0,0))
        b,c = responses[m]
        code = 4*i*j+2*b+c
        law[code] += (x if i else y)*(x if j else y)*modes[m]
    for i in range(8):
        j = ((i<<1)&7)+(i>>2)
        k = ((j<<1)&7)+(j>>2)
        avg = (law[i]+law[j]+law[k])/3
        assert avg.lo <= target[i] <= avg.hi
        assert avg.hi-avg.lo < F(1,10**77)
    print("20 hidden assignments per role: 8 rational target cells enclosed to < 1e-77")


def swap_weights(r, s, n):
    p, q = F(57,100), r/F(57,100)
    g, t = n/r, s/r
    k = 2*s/((1-p)*(1-q))
    b, c = (r-p*g-t)/(1-p), (r-q*g)/(1-q)
    return p,q,(g,k,b-k,c-k,1-g-t-b-c+k,t)


def check_swap_strip():
    # At fixed r each of the six weights is affine in visibility.
    for r in pieces(F(47,160),F(59,200),1024):
        a = r*(1-r)
        for nu in (F(999,1000),F(1)):
            h = 2*nu*a*a.sqrt()
            _,_,weights = swap_weights(r,a-h,3*r*r-F(3,2)*r+h)
            assert all(w.lo > 0 for w in weights)
    print("1,024 r boxes at both visibility endpoints: six-mode swap model positive")


def check_flag_lift():
    """Exact comparison against a coherent sum over the eight Born histories."""
    r = F(16641,56641)
    s = F(3355491240000,181715819382721)
    n = F(2642068988163,363431638765442)
    d = 3*s
    negative = [1-3*r+d+2*n,r-n-d,r-n-d,d,r-n,0,0,n]
    p,q,modes = swap_weights(r,s,n)
    swapped = [F(0)]*8
    for i,j,m in product(range(2),range(2),range(6)):
        b,c = ((i,j),(1-i,1-j),(1-i,0),(0,1-j),(0,0),(1,0))[m]
        swapped[4*i*j+2*b+c] += (p if i else 1-p)*(q if j else 1-q)*modes[m]
    assert all(w>0 for w in modes) and sum(modes)==1
    assert [swapped[i] for i in (3,5,6,7)]==[2*s,0,s,n]
    born, ordinary, swap_law = {}, {}, {}
    for word in product(range(4),repeat=3):
        fine = sum(o in (1,2) for o in word)
        amplitude, prob = 0, F(0)
        for flags in product(range(2),repeat=3):
            local = [(1-flags[i-1],flags[i]) for i in range(3)]
            coeff, mixed = 1, F(1,8)
            for out,(left,right) in zip(word,local):
                if left == right:
                    ok = out == 3*left
                    coeff *= ok
                    mixed *= ok
                elif out not in (1,2):
                    coeff, mixed = 0, F(0)
                else:
                    coeff *= ((200,129),(129,-200))[left][out-1]
                    mixed *= (1-r) if out == 1+left else r
            amplitude += coeff
            if len(set(flags)) == 2:
                prob += mixed
        born[word] = F(amplitude**2,8*56641**fine)
        swap_law[word] = prob
        if fine == 3:
            count = word.count(2)
            positive = (1-3*r/2,0,r/2,0)[count]
            complement = sum(2**(2-i) for i,o in enumerate(word) if o==1)
            swap_law[word] += F(positive+swapped[complement],8)
            prob += F(positive+negative[complement],8)
        ordinary[word] = prob
    assert sum(born.values()) == sum(ordinary.values()) == 1
    coarse = [w for w in born if any(o in (0,3) for o in w)]
    assert len(coarse)==56 and all(ordinary[w]==born[w] for w in coarse)
    for j in range(4):
        group = [w for w in product((1,2),repeat=3) if w.count(2)==j]
        assert sum(ordinary[w]-born[w] for w in group)==0
    assert sum(ordinary[w]!=born[w] for w in born)==6
    assert sum(abs(ordinary[w]-born[w]) for w in born)/2 == s/2
    for w in born:
        if w in coarse:
            assert swap_law[w]==born[w]
        else:
            other = (w[1],w[0],w[2])
            assert swap_law[w]+swap_law[other]==born[w]+born[other]
            mask = sum(2**(2-i) for i,o in enumerate(w) if o==2)
            sign = int(mask in (4,3))-int(mask in (2,5))
            assert swap_law[w]-born[w]==sign*s/8
    assert sum(swap_law[w]!=born[w] for w in born)==4
    assert sum(abs(swap_law[w]-born[w]) for w in born)/2 == s/4
    print("64 exact Born cells: 56 labeled coarse-containing matches, 4 fine counts,"
          " 6 labeled discrepancies, TV = s/2")
    print("24 rational hidden assignments: 60/64 exact labeled Born cells,"
          " all swap orbits exact, TV = s/4")


if __name__ == "__main__":
    continuum()
    enumerate_point()
    check_swap_strip()
    check_flag_lift()
