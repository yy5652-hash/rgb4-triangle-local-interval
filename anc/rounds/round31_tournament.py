"""Integer interval certificate for iid stochastic comparisons with tied classes."""
from collections import Counter
from math import isqrt


SCALE = 10**12


def mul(x, y):
    return x*y//SCALE


def up(x, y):
    return -(-x*y//SCALE)


def ceildiv(x, y):
    return -(-x//y)


def classify(box, error, visibility):
    (r, R), (t, T), (k, K) = box
    one = SCALE
    # Capitals are upper endpoints. All products below use nonnegative factors.
    qm = mul(r, one-r)
    h = 2*mul(visibility, mul(qm, isqrt(qm*one)))
    s = up(R, one-R)-h+error
    H = 3*up(R, R)-h+2*error
    cap = -(-(3*s+H)//6)
    m = mul(mul(t, t), one-K)//2
    M = (up(up(T, T), one-k)+1)//2
    ab = max(0, r-error-up(T, one-t)-M)
    AB = R+error-mul(t, one-T)-m
    D = up(one-t, one-t)-4*ab
    if AB < ab or D < 0:
        return 'roots'
    c = mul(t, k)
    if 2*k > one:
        c = max(c, mul(t, one+isqrt((2*k-one)*one))//2)
    # b >= c; hence 2c <= a+b and ab >= c(a+b-c).
    if 2*c > one-t or AB < mul(c, max(0, one-T-c)):
        return 'order'
    a = min(one, (one-t+isqrt(D*one)+2)//2)
    E = mul(ab, t)+mul(one-T, m)
    if 2*K < one:
        E += mul(mul(mul(mul(t, t), t), one-K), one-2*K)//6
    if E > cap:
        return 'distinct'
    b = max(c, one-T-a)
    e = mul(ab, c)
    cost = mul(b, mul(c, c))
    cmax = up(T, isqrt(K*one)+1)
    amin = (one-T)//2
    penalty = 0
    if e:
        for _ in range(6):
            # Outward rounding of theta limits from d and W.
            if penalty > s or 3*(E+penalty) > H:
                return 'orientation'
            lo = max(0, one-ceildiv((s-penalty)*one, e))
            hi = min(one, ceildiv((H-3*(E+penalty))*one, 3*e))
            # For any outside class a tournament on four vertices has at
            # least two transitive triples. The lower bound on d is concave
            # in the largest tail mass z, so its minimum is at an endpoint.
            candidates = []
            for z in (c, max(c, min(cmax, t))):
                outside = max(0, t-z)
                g = mul(ab, z)
                extra = mul(mul(b, z), outside)
                slope = g-mul(mul(amin, z), outside)
                if slope > 0 and g+extra+penalty > s:
                    candidates.append((g+extra+penalty-s)*one//slope)
                else:
                    candidates.append(0)
            lo = max(lo, min(candidates))
            if lo > hi:
                return 'orientation'
            penalty = mul(cost, min(mul(lo, one-lo), mul(hi, one-hi)))
            if E+penalty > cap:
                return 'orientation'
    return None


def certify(low, high, visibility, error):
    stack = [(((low, high), (0, SCALE), (0, SCALE)), 0)]
    counts = Counter()
    depth = 0
    while stack:
        box, d = stack.pop()
        reason = classify(box, error, visibility)
        if reason:
            counts[reason] += 1
            depth = max(depth, d)
            continue
        if d >= 90:
            raise ValueError(('unresolved', box))
        weights = (160, 80, 2)
        i = max(range(3), key=lambda j: weights[j]*(box[j][1]-box[j][0]))
        left, right = box[i]
        mid = (left+right)//2
        assert left < mid < right
        for interval in ((left, mid), (mid, right)):
            stack.append((box[:i]+(interval,)+box[i+1:], d+1))
    print('leaves', sum(counts.values()), 'depth', depth, dict(counts))


if __name__ == '__main__':
    point = 16641*SCALE//56641
    certify(point, point+1, 997394610000, 0)
    certify(47*SCALE//160, 149*SCALE//500, 999*SCALE//1000, 13*SCALE//100000)
