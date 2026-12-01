"""Supply upper bounds for independent upper-rounded verifier; no primary imports."""
from fractions import Fraction as R
from sys import argv
from math import ceil
import itertools


def rows(strip):
    scale = 6 * 2**43
    if strip:
        l,u = R(47,160), R(149,500)
        v = l*(1-l)
        # Check an independent, rational tangent enclosure at l by squaring.
        q,k = R(1847283,10**8), R(6987910,10**8)
        assert 0 < v-q and (v-q)**2 < 4*v**3
        assert 0 < 3*l*l-k and (3*l*l-k)**2 < 4*v**3
        def caps(r):
            return q - R(7,50)*(r-l) + R(5,10**6), k + R(5,4)*(r-l) + R(5,10**6)
        err=R(1,10**6)
    else:
        l=u=R(16641,56641)
        h=R(25800,56641)
        assert h*h==l*(1-l)
        def caps(r):
            return h*h-2*h**3+R(3312,10**8), 3*r*r-2*h**3+R(3312,10**8)
        err=0
    directions=[(1,0,0),(-1,0,0),(0,1,0),(0,0,1),(14,100,0),(-125,0,100),
                (-6691,7605,2395),(-6692,7604,2396),(-67,76,24)]
    directions.extend((a,b,100-b) for a,b in itertools.product(
        (-60,-70,-40,-20,0,20,-75,-67,-45,-35), (0,50,65,70,75,77,80,85,90,100)))
    for a,b,c in dict.fromkeys(directions):
        limits=[]
        for r in (l,u):
            two_cap, extra_cap = caps(r)
            limits.append(a*r+b*two_cap+c*extra_cap+(abs(a)+b+2*c)*err)
        bound=ceil(max(limits)*scale)
        # All signed 64-bit dot products stay within range. k may be 2.
        assert (abs(a)+abs(b)+2*abs(c))*(scale+200)<2**63-1
        yield a,b,c,bound


if __name__=='__main__':
    assert argv[1] in ('point','strip')
    for x in rows(argv[1]=='strip'):
        print(*x)
