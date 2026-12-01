"""Independent interval replay with centred powers and direct four-word enumeration."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import comb, lcm

from round14_interval import coefficients, orbits
from round14_web import EDGES
from round15_weights import KNOTS, WITNESS


def main():
    lo,hi=map(F,KNOTS)
    assert (lo,hi)==(F(129999,200000),F(649999,10**6))
    mid,rad=(lo+hi)/2,(hi-lo)/2
    # Powers in z of (1+z^2)^3, z^2(1+z^2)^2, z^2(1-z)^2, 3z^4(1+z^2)-2z^3.
    factors=([1,0,3,0,3,0,1],[0,0,1,0,2,0,1],[0,0,1,-2,1],[0,0,0,-2,3,0,3])
    basis=[[sum(v*comb(i,j)*mid**(i-j)*rad**j for i,v in enumerate(p) if i>=j)
            for p in factors] for j in range(7)]
    den=lcm(*(v.denominator for row in basis for v in row))
    basis=[[int(v*den) for v in row] for row in basis]
    values=[None]*65536
    positive=None
    for row,orbit in zip(coefficients(WITNESS),orbits(),strict=True):
        n=len(orbit)
        assert 48%n==0
        cs=tuple(sum(a*b for a,b in zip(row,v))* (48//n) for v in basis)
        if sum((-1)**i*v for i,v in enumerate(cs))>0:
            positive=orbit[0]
        for g in orbit:
            values[g]=cs
    assert positive is not None and None not in values
    def pack(base,words):
        bits=dict(zip(EDGES[:4],((base>>i)&1 for i in range(4))))
        for j,word in enumerate(words):
            bits.update({(v,j+4):(word>>v)&1 for v in range(4)})
        return sum(bits[e]<<i for i,e in enumerate(EDGES))
    count=0
    for base in range(16):
        small={t:values[pack(base,t)] for t in combinations_with_replacement(range(16),3)}
        for words in combinations_with_replacement(range(16),4):
            cs=[sum(x) for x in zip(*(small[t] for t in combinations(words,3)),strict=True)]
            assert cs[0]+sum(map(abs,cs[1:]))<0, (base,words)
            count+=1
    assert count==62016
    print(count,'strict centred-power bounds; positive three-column graph at left endpoint',positive)


if __name__=='__main__':
    main()
