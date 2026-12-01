"""Independent checks using full cell tables and Bernstein polynomials."""
from fractions import Fraction as Q
from itertools import product
from math import comb, prod


def add(*polys):
    return [sum(p[i] for p in polys if i < len(p)) for i in range(max(map(len, polys)))]


def mul(*polys):
    out = [1]
    for p in polys:
        tmp = [0] * (len(out)+len(p)-1)
        for i, x in enumerate(out):
            for j, y in enumerate(p):
                tmp[i+j] += x*y
        out = tmp
    return out


def positive(p):
    n = len(p)-1
    controls = [sum(Q(comb(i,j),comb(n,j))*p[j] for j in range(i+1)) for i in range(n+1)]
    assert min(controls) > 0
    return len(controls)


def strip():
    a, b = Q(47,160), Q(149,500)
    r = [a,b-a]
    one_minus = [1-a,a-b]
    # Rational chord. Prove it lies below the physical coefficient by squaring.
    chord = [Q(755196,10**6),Q(764690-755196,10**6)]
    phys_sq = mul([64*Q(999,1000)**2],r,r,r,one_minus,one_minus,one_minus)
    counts = [positive(add(phys_sq,mul([-1],chord,chord)))]
    m = [Q(1,2000)]
    s = add(m,mul([2],r),mul([2],r,r),mul([-1],chord))
    base = add([1],mul([-2],r))
    den = mul([4096],r,r,r,r)
    num = add(mul([64],r,r,r),[-1])
    rem = add(mul(num,num),mul([-3],s,base,den))
    square = add(mul(rem,rem),mul([-12],s,s,s,den,den))
    common = add([1],mul([-7],r),mul([6],r,r),chord,mul([-1],m))
    counts += [positive(p) for p in (s,num,rem,square,common)]
    print("whole-strip Bernstein controls:", counts)


def independent_crossing():
    # Direct polynomial comparison. Eliminate sqrt(Yx) first only after
    # bracketing the input radical via a distinct rational Newton iteration.
    r1 = Q("0.2969415792117577350242485419041815834481302478954404786")
    R = Q(1031144795209,3472551045209)
    y = 1-2*R
    h = Q(199999999,200000000)*Q(2*1015453*1562500,1015453**2+1562500**2)**3
    for r, side in ((r1,-1),(r1+Q(1,10**55),1)):
        x = 1-2*r
        factor = (1-2*y)*(x-y)/y
        # KQ(x) compared with h+factor*(x+y+sqrt(xy)).
        high = Q(1)
        for _ in range(8):
            high = (high+x*y/high)/2
        low = x*y/high
        endpoints = [h+factor*(x+y+v) for v in (low,high)]
        assert all(v > 0 and side*((1-x*x)**3-v*v)>0 for v in endpoints)


def tables():
    r = Q(16641,56641)
    K = Q(51600,56641)**3
    bits = list(product(range(2),repeat=3))
    x = 1-2*r
    born = {}
    for w in bits:
        signs = [(-1)**v for v in w]
        born[w] = (1+x*x*sum(signs[i-1]*signs[i] for i in range(3))+K*prod(signs))/8
    total = 0
    for numerators in product((0,3,11,18),repeat=4):
        minus = {w:Q(n,1000) for w,n in zip([(0,1,1),(1,0,1),(1,1,0),(1,1,1)],numerators)}
        for i in range(3):
            minus[tuple(int(i==j) for j in range(3))] = r-sum(v for w,v in minus.items() if w[i])
        minus[(0,0,0)] = 1-sum(minus.values())
        plus = {w:2*born[w]-minus[tuple(1-v for v in w)] for w in bits}
        if min(plus.values()) < 0 or min(minus.values()) < 0:
            continue
        assert sum(plus.values()) == 1 and all(sum(p for w,p in plus.items() if w[i])==r for i in range(3))
        for i,v in product(range(3),range(2)):
            u = [p for w,p in plus.items() if w[i]==v]
            assert (1-2*v)*(u[0]*u[3]-u[1]*u[2]) > 0
        if not any(numerators):
            # Exact perturbation both above and below the claimed minimizer.
            u = [p for w,p in plus.items() if w[0]]
            left = Q("0.0536064135058133970027383064018362889029304143898337537")
            for eps, sign in ((left,-1),(left+Q(1,10**55),1)):
                d = (u[0]+u[3]+eps)/2
                after = [d,u[1]-eps,u[2],d]
                assert min(after) > 0 and sum(after)==sum(u)
                assert sum(abs(a-b) for a,b in zip(after,u)) == 2*eps
                assert sign*(after[0]*after[3]-after[1]*after[2]) > 0
        total += 1
    assert total > 100
    print("full moment-inversion pairs:", total, "; exact perturbations and both crossings verified")
    counts = [68522499325442,90711374337279,6710982480000,2642068988163]
    companion = {w:Q(counts[sum(w)],363431638765442) for w in bits}
    parity = {w:1-3*r/2 if sum(w)==0 else r/2 if sum(w)==2 else 0 for w in bits}
    assert sum(companion.values()) == 1 and min(companion.values()) > 0
    for w in bits:
        assert parity[w]+companion[tuple(1-v for v in w)] == 2*born[w]
    print("XOR construction: all eight required companion cells checked")


if __name__ == "__main__":
    strip()
    independent_crossing()
    tables()
