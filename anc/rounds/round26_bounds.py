"""Exact scalar and interval certificates for Round 26. Standard library only."""
from fractions import Fraction as F
from math import isqrt


def sqrt_bounds(x, places=80):
    scale = 10**places
    n = isqrt(x.numerator * scale**2 // x.denominator)
    lo = F(n, scale)
    return lo, lo if lo * lo == x else F(n + 1, scale)


def change_grid(sign, left, right, places=55):
    """Consecutive decimal grid points straddling an increasing zero."""
    scale = 10**places
    a, b = int(left * scale), int(right * scale)
    assert sign(F(a, scale)) < 0 < sign(F(b, scale))
    while b - a > 1:
        m = (a + b) // 2
        if sign(F(m, scale)) < 0:
            a = m
        else:
            b = m
    assert sign(F(a, scale)) < 0 < sign(F(b, scale))
    return [f"0.{n:0{places}d}" for n in (a, b)]


def below_overlap(r, proposed):
    """Certify S > proposed for r>1/4 using an upper bound on the radical."""
    assert r > F(1, 4) and proposed >= 0
    upper_root = sqrt_bounds(proposed / 3)[1]
    return (r - 1 / (64 * r**2))**2 > 3 * proposed * (1 - 2*r + 2*upper_root)


def uniform_modes():
    a, z, floor = F(47, 160), F(149, 500), F(999, 1000)
    margin = F(1, 2000)
    for i in range(256):
        lo, hi = [a + (z-a)*j/256 for j in (i, i+1)]
        k = floor * sqrt_bounds(4*lo*(1-lo))[0]**3
        required = 2*hi + 2*hi**2 - k + margin
        assert below_overlap(lo, required)
        # p000 >= e-r and each singleton <= s.
        assert 1-4*hi+3*lo**2+k/4 - 3*(hi-lo**2-k/4) > margin
    print("256 closed rational intervals, four strong-mode margins > 1/2000")


def referee_point():
    r = F(16641, 56641)
    k = F(51600, 56641)**3
    assert k*k == (4*r*(1-r))**3
    h = k/4
    s, b, T, e = r-r*r-h, h-r*r, 3*r*r-h, 1-3*r+3*r*r+h
    assert min(e,s,b,T,1-3*r) > 0 and s+2*b+T == r
    assert (r*r*(3-4*r)-h)/r == -F(344002881, 3208202881)
    radius_sign = lambda v: (r+v)**2-4*b*r
    a, c = change_grid(radius_sign, F(53,1000), F(54,1000))
    assert radius_sign(T-s) < 0 and T > s
    eps = F(57,1000)
    assert (e-T/2-eps)*(b-eps) > (s+eps)**2 and min(e-T/2,b) > eps
    overlap = F(41,5000)
    loss = 2*overlap/3
    assert below_overlap(r, overlap)
    assert (s+T-loss+eps)**2 < 4*(b-eps)*(b+loss)
    assert b-2*s-T < 0    # The relaxed maximizer need not have four strong modes.
    print("relaxed TV radius:", a, c)
    print("ordinary companion: S > 41/5000, TV > 57/1000")


def unsimplified_crossing():
    z = F(1015453,1562500)
    R = z*z/(1+z*z)
    y = 1-2*R
    C = (1-2*y)/y
    target = F(199999999,200000000)*(2*z/(1+z*z))**3

    def sign(r):
        x = 1-2*r
        low, high = sqrt_bounds(4*r*(1-r))
        v, w = sqrt_bounds(y*x)
        lower = low**3-target-C*(x-y)*(x+w+y)
        upper = high**3-target-C*(x-y)*(x+v+y)
        assert lower > 0 or upper < 0
        return 1 if lower > 0 else -1

    print("Round 25 unsimplified crossing:", *change_grid(sign, F(2969,10000), R))


if __name__ == "__main__":
    uniform_modes()
    referee_point()
    unsimplified_crossing()
