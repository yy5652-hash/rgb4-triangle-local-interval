"""Exact four-class construction. Independently contract the 216 raw source triples."""
from collections import defaultdict
from itertools import combinations, product
from math import prod
from sympy import Poly, QQ, Rational as F, expand, groebner, symbols


def verify():
    z, b, p = symbols("z b p")
    r = F(16641, 56641)
    q = r*(1-r)
    interference = 2*F(200*129, 56641)**3
    a = F(44954552, 10**8)
    u = 1-a-z
    v = r-a*z-(a+z)*u
    polynomial = Poly(3*a*z*u+(a+z)*v-(4*r*r-r)/2, z)
    d = (a+z)*v
    vis = (q-d)/interference
    low, high = F(9, 1000), F(1, 100)
    assert polynomial.count_roots(low, high) == 1
    for test in (u, v, u**2-4*v, vis-F("0.9973946027"), F("0.9973946028")-vis):
        test = Poly(test, z)
        # Refine the chosen root before checking signs near it.
        low, high = polynomial.refine_root(low, high, eps=F(1, 10**65))
        assert test.count_roots(low, high) == 0 and test.eval(low) > 0
    # b is the larger root of x^2-u*x+v; p is the smaller root of p*(1-p)=r/2.
    relations = groebner([p*p-p+r/2, b*b-u*b+v, polynomial.as_expr()],
                         p, b, z, domain=QQ)
    # Negative labels A,Z,B,C. Edges A->Z->B,C->A create two cycles.
    wins = {(0, 1), (1, 2), (1, 3), (2, 0), (3, 0), (2, 3)}
    half = F(1, 2)
    masses = [a*half, z*half, b*half, (u-b)*half, (1-p)*half, p*half]
    raw = defaultdict(int)
    for labels in product(range(6), repeat=3):
        obs = []
        for i, y in enumerate(labels):
            x = labels[i-1]
            if (x >= 4) != (y >= 4):
                obs.append(3 if y >= 4 else 0)
            elif y >= 4:
                obs.append(1+((x-4) ^ (y-4)))
            else:
                obs.append(2-int((x, y) in wins))
        raw[tuple(obs)] += prod(masses[j] for j in labels)
    bras = ((1, 0, 0, 0), (0, 200, 129, 0), (0, 129, -200, 0), (0, 0, 0, 1))
    for word in product(range(4), repeat=3):
        amps = [prod(bras[o][2*(1-f[i-1])+f[i]] for i, o in enumerate(word))
                for f in product(range(2), repeat=3)]
        cross = sum(x*y for x,y in combinations(amps, 2))
        denom = 8*56641**sum(o in (1, 2) for o in word)
        difference = denom*raw[word] - sum(x*x for x in amps) - 2*vis*cross
        assert relations.reduce(expand(difference))[1] == 0, word
    print("216 contractions, 64 exact Born cells; visibility", vis.subs(z, (low+high)/2).evalf(56))


if __name__ == "__main__":
    verify()
