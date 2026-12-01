"""Integer score thresholds for the four-state deterministic cyclic exclusion."""
from fractions import Fraction as F
from math import isqrt
import sys

SCALE = 180_000_000_000_000
LEFT, RIGHT = F(47,160), F(149,500)
REF = F(16641,56641)
HREF = F(25800,56641)


def thresholds(mode):
    assert HREF**2 == REF*(1-REF)
    if mode == 'strip':
        lo, hi = LEFT, RIGHT
        D, err = F(1,200000), F(1,1000000)
        Q, K = F(18473,10**6), F(6988,10**5)
        h2 = lo*(1-lo)
        root_lo = F(isqrt((h2*10**24).__floor__()), 10**12)
        assert h2 - 2*h2*root_lo < Q and 3*lo**2 - 2*h2*root_lo < K
    elif mode == 'point':
        lo = hi = REF
        D, err = F(3312,10**8), F(0)  # 0.00003312
        Q, K = HREF**2-2*HREF**3, 3*REF**2-2*HREF**3
    else:
        raise ValueError(mode)
    rows = [(100,0,0),(-100,0,0),(0,100,0),(0,0,100),
            (14,100,0),(-125,0,100),(-6691,7605,2395),(-6692,7604,2396),(-67,76,24),(-66,76,24),(-68,76,24)]
    rows += [(a,b,100-b) for b in (50,65,70,75,77,80,85,90,100,0)
             for a in (-75,-67,-60,-45,-35,-20,0,20)]
    for a,b,c in dict.fromkeys(rows):
        cap = max(a*r + b*(Q-F(14,100)*(r-lo)) + c*(K+F(5,4)*(r-lo))
                  for r in (lo,hi)) + (b+c)*D + (abs(a)+b+2*c)*err
        threshold = -((-cap*SCALE).__floor__())
        yield a,b,c,threshold


if __name__ == '__main__':
    for row in thresholds(sys.argv[1]):
        print(*row)
