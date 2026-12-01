"""Integer certificate for the face with no doubletons. No dependencies."""

from itertools import product


# All four coordinates are dyadic subdivisions of [0, SCALE].
SCALE = 2000 * 2**18


def simplex_box(a, b):
    if a[0]+b[0] > SCALE:
        return None
    return [(a[0], min(a[1], SCALE-b[0])),
            (b[0], min(b[1], SCALE-a[0])),
            (max(0, SCALE-a[1]-b[1]), SCALE-a[0]-b[0])]


def separates(p, q, mean, triple):
    # Find positive lambda, mu with A lambda + B mu > C on every label.
    # The means and triple here are in integer units SCALE and SCALE^2.
    rows = [(mean-a[1], mean-b[1], triple-a[0]*b[0])
            for a, b in zip(p, q)]
    rows += [(mean, mean, triple), (0, 1, 0)]
    lower = [(a,b,c) for a,b,c in rows if b > 0]
    upper = [(a,b,c) for a,b,c in rows if b < 0]
    lines = [(a,c) for a,b,c in rows if b == 0]
    lines += [(f*b-a*g, h*b-c*g)
              for (a,b,c), (f,g,h) in product(lower, upper)]
    lo, hi = (0,1), None
    for a,c in lines:
        if a == 0:
            if c >= 0:
                return False
        elif a > 0:
            if c*lo[1] > a*lo[0]:
                lo = (c,a)
        elif hi is None or (-c)*hi[1] < (-a)*hi[0]:
            hi = (-c,-a)
    return hi is None or lo[0]*hi[1] < hi[0]*lo[1]


def certify(k, mean, triple):
    # Arrange p's and q's three entries with exactly k shared labels.
    # Sorting within shared/exclusive labels of p, and within q's exclusive
    # labels, only changes their names.
    zero = [(0,0)]
    stack = [((0, SCALE),)*4]
    leaves = depth = 0
    while stack:
        box = stack.pop()
        p, q = simplex_box(*box[:2]), simplex_box(*box[2:])
        leaves += 1
        if p is None or q is None:
            continue
        if any(z[i][1] < z[i+1][0] for z,indices in
               ((p,range(k-1)), (p,range(k,2)), (q,range(k,2)))
               for i in indices):
            continue
        p = p+zero*(3-k)
        q = q[:k]+zero*(3-k)+q[k:]
        if sum(a[1]*b[1] for a,b in zip(p,q)) < mean*SCALE:
            continue
        if separates(p,q,mean,triple):
            continue
        i = max(range(4), key=lambda j: box[j][1]-box[j][0])
        a,b = box[i]
        assert (b-a) % 2 == 0 and b-a > 1, (k,box)
        mid = (a+b)//2
        depth = max(depth, (SCALE//(b-a)).bit_length())
        stack.extend(box[:i]+(part,)+box[i+1:] for part in ((a,mid),(mid,b)))
        leaves -= 1
    return leaves, depth


if __name__ == "__main__":
    for m,t in ((227*SCALE//800,93*SCALE**2//2000),
                (143*SCALE//500,6*SCALE**2//125)):
        print("Leaves and max coordinate splits by common support size:",
              [certify(k,m,t) for k in range(4)], flush=True)
