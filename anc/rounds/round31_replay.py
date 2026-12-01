"""Independent rational replay, using concavity in the cycle probability."""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from itertools import product
from math import prod
from math import isqrt


def sqrt_lo(x):
    precision = 10**25
    return F(isqrt(x.numerator*precision**2//x.denominator), precision)


def sqrt_hi(x):
    return sqrt_lo(x)+F(1, 10**25)


def rejects(box, nu, tv):
    (r, R), (t, T), (k, K) = box
    h = 2*nu*r*(1-r)*sqrt_lo(r*(1-r))
    s, H = R*(1-R)-h+tv, 3*R*R-h+2*tv
    # Product of the first two atoms from the total distinct-pair probability.
    p = max(0, r-tv-T*(1-t)-T*T*(1-k)/2)
    P = R+tv-t*(1-T)-t*t*(1-K)/2
    discriminant = (1-t)**2-4*p
    if discriminant < 0 or P < p:
        return True
    top = (1-t+sqrt_hi(discriminant))/2
    third = t*k
    if 2*k > 1:
        third = max(third, t*(1+sqrt_lo(2*k-1))/2)
    if 2*third > 1-t or P < third*max(0, 1-T-third):
        return True
    second = max(third, 1-T-top)
    E = p*t+(1-T)*t*t*(1-K)/2 + t**3*(1-K)*max(0,1-2*K)/6
    budget = (3*s+H)/6
    if E > budget:
        return True
    last = max(third, min(t, T*sqrt_hi(K)))
    abcs = (third, last)
    base = [p*z + second*z*max(0,t-z) for z in abcs]
    slope = [(1-T)*z*max(0,t-z)/2-p*z for z in abcs]
    mass = p*third
    penalty = second*third**2

    def violated(x):
        L = penalty*x*(1-x)
        return ((E+L > budget) |
                ((3*(E+mass*x+L) > H) << 1) |
                ((min(base[j]+x*slope[j] for j in (0,1))+L > s) << 2))

    # Each of the three functions is concave. A common positive sign at
    # both ends excludes the closed interval, even for the minimum of lines.
    left, right = F(0), F(1)
    fl, fr = violated(left), violated(right)
    if not (fl and fr):
        return False
    intervals = [(left, right, fl, fr, 0)]
    while intervals:
        l, u, fl, fr, d = intervals.pop()
        if fl & fr:
            continue
        if d == 32:
            return False
        m = (l+u)/2
        fm = violated(m)
        if not fm:
            return False
        intervals.extend(((l,m,fl,fm,d+1),(m,u,fm,fr,d+1)))
    return True


def verify(l, u, nu, tv):
    boxes = [(((l,u),(F(0),F(1)),(F(0),F(1))), 0)]
    leaves = depth = 0
    while boxes:
        box, d = boxes.pop()
        if rejects(box, nu, tv):
            leaves += 1
            depth = max(depth, d)
            continue
        assert d < 85, box
        i = max(range(3), key=lambda j: (60,36,1)[j]*(box[j][1]-box[j][0]))
        lo, hi = box[i]
        mid = (lo+hi)/2
        boxes.extend((box[:i]+(part,)+box[i+1:],d+1) for part in ((lo,mid),(mid,hi)))
    print("rational concavity replay", leaves, "leaves; maximum depth", depth, flush=True)


def replay_model():
    # Independently count the eight negative words, then use only their
    # one-body marginals on mixed flags. The reference uses normalized bras.
    with localcontext() as context:
        context.prec = 94
        r = D(16641)/56641
        a = D("0.44954552")
        target_pair = (4*r*r-r)/2
        lo, hi = D(".009"), D(".010")
        for _ in range(290):
            z = (lo+hi)/2
            u = 1-a-z
            v = r-(a+z)*u-a*z
            if (a+z)*v+3*a*z*u > target_pair:
                hi = z
            else:
                lo = z
        assert hi-lo < D("1e-85")
        b = (u+(u*u-4*v).sqrt())/2
        weights = [a,b,u-b,z]
        arrows = {(0,3),(3,1),(3,2),(1,0),(2,0),(1,2)}
        bits = tuple(product(range(2), repeat=3))
        negative = dict.fromkeys(bits, D(0))
        for i,j,k in product(range(4), repeat=3):
            word = (int((k,i) in arrows),int((i,j) in arrows),int((j,k) in arrows))
            negative[word] += weights[i]*weights[j]*weights[k]
        s = negative[1,1,0]
        nu = (r*(1-r)-s)/(2*(r*(1-r)).sqrt()**3)
        assert D("0.9973946027") < nu < D("0.9973946028")
        root = D(56641).sqrt()
        bras = [(1,0,0,0),(0,200/root,129/root,0),(0,129/root,-200/root,0),(0,0,0,1)]
        maximum = D(0)
        for word in product(range(4), repeat=3):
            amps = [prod(bras[o][2*(1-f[i-1])+f[i]] for i,o in enumerate(word)) for f in bits]
            diagonal = sum(x*x for x in amps)
            born = (nu*sum(amps)**2+(1-nu)*diagonal)/8
            if all(o in (1,2) for o in word):
                plus = {0:1-3*r/2, 2:r/2}.get(word.count(2),0)
                value = (negative[tuple(2-o for o in word)]+plus)/8
            else:
                value = D(0)
                for f in bits:
                    if all(f[i-1] == f[i] for i in range(3)):
                        continue
                    rates = []
                    for i,o in enumerate(word):
                        if f[i-1] != f[i]:
                            rates.append(int(o == 3*f[i]))
                        else:
                            rates.append(r if o == 1+f[i] else (1-r if o == 2-f[i] else 0))
                    value += D(prod(rates))/8
            maximum = max(maximum, abs(value-born))
        assert maximum < D("1e-80")
        print("independent sector/amplitude replay: 64 differences below 1e-80")


if __name__ == "__main__":
    point = F(16641,56641)
    verify(point, point, F("0.99739461"), F(0))
    verify(F(47,160), F(149,500), F("0.999"), F(13,100000))
    replay_model()
