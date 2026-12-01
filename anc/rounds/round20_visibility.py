"""Exact outward-rounded interval certificates. Python standard library only."""
from fractions import Fraction as F
from itertools import product


class Box:
    scale = 10**90

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    @classmethod
    def of(cls, x, y=None):
        if isinstance(x, cls):
            return x
        low = F(x)*cls.scale
        high = F(x if y is None else y)*cls.scale
        return cls(low.__floor__(), high.__ceil__())

    def __add__(self, other):
        other = Box.of(other)
        return Box(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-Box.of(other))

    def __rsub__(self, other):
        return Box.of(other) + (-self)

    def __mul__(self, other):
        other = Box.of(other)
        ends = [a*b for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return Box(min(ends)//self.scale, -(-max(ends)//self.scale))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = Box.of(other)
        assert other.hi < 0 or other.lo > 0
        reciprocal = Box(self.scale**2//other.hi, -(-self.scale**2//other.lo))
        return self*reciprocal


def model(r, x):
    one = 1
    s = 2*r*r-r/2
    xy = (r-x*x)/2
    y = xy/x
    w = one-x-y
    e = one-2*w
    a = (s*e-r*(r-w))/(r*(x-e)+xy*e)
    c = (s-a*xy)/r
    gap = (one-2*a)*w*w+c*e-s
    return gap, (x,y,w), (a,a,one-2*a-c,c)


def root_bracket(r):
    low, high = F(45,100), F(47,100)
    assert model(r,low)[0]*model(r,high)[0] < 0
    for _ in range(245):
        mid = (low+high)/2
        if model(r,low)[0]*model(r,mid)[0] <= 0:
            high = mid
        else:
            low = mid
    return low, high


def plane(p, z):
    rows = []
    for alpha,beta in product(product((0,1),repeat=3), product((0,1),repeat=4)):
        ma = sum(p[i] for i in range(3) if alpha[i])
        mb = sum(z[j] for j in range(4) if beta[j])
        ac = bc = triple = 0
        for i, row in enumerate(((3,), (1,3), (1,2))):
            for j in row:
                mass = p[i]*z[j]
                if alpha[i]:
                    ac += mass
                if beta[j]:
                    bc += mass
                    if alpha[i]:
                        triple += mass
        ab = ma*mb
        score = 177*(bc-triple)+77*(ac-triple)+176*(ab-triple)+570*(ab+ac+bc-triple)
        rows.append((ma, mb, score))

    active = (10,73,97)
    def diff(i):
        return tuple(a-b for a,b in zip(rows[i],rows[10]))

    x1,y1,t1 = diff(73)
    x2,y2,t2 = diff(97)
    det = x1*y2-x2*y1
    assert det.hi < 0
    first, second = (t1*y2-t2*y1)/det, (x1*t2-x2*t1)/det
    residuals = []
    for j in range(128):
        if j not in active:
            ma, mb, cost = diff(j)
            residuals.append((cost-first*ma-second*mb).lo)
    return min(residuals)


def positive_visibility(r, c, bound):
    s = 2*r*r-r/2
    num = 3*r*r-3*s+r*c
    h2 = r*(1-r)
    return num.lo > 0 and (num*num-4*bound*bound*h2*h2*h2).lo > 0


def uniform_slab():
    start, stop = F(47,160), F(149,500)
    # Adaptive splitting is only used to tighten rational interval enclosures.
    # Every accepted cell records an IVT bracket that works throughout that cell.
    regions = 16
    stack = [(start+(stop-start)*j/regions,start+(stop-start)*(j+1)/regions,4,j)
             for j in range(regions)]
    hulls = [[None]*4 for _ in range(regions)]
    count = signs = depth = 0
    while stack:
        low,high,d,region = stack.pop()
        mid = (low+high)/2
        radius = F(1,30000)
        center = F(458595,10**6)-F(935,1000)*(mid-start)
        xl,xu = center-radius,center+radius
        r = Box.of(low, high)
        gl = model(r,Box.of(xl))[0]
        gu = model(r,Box.of(xu))[0]
        pbox = Box.of(xl,xu)
        _, p, z = model(r,pbox)
        if (gl.hi < 0 < gu.lo or gu.hi < 0 < gl.lo) and min(
                b.lo for b in (*p,*z))>0 and positive_visibility(r,z[3],F(989,1000)):
            count += 1
            signs += 2
            depth = max(depth,d)
            for i,v in enumerate((p[0],p[1],z[0],z[3])):
                prev = hulls[region][i]
                # Endpoint coordinates in millionths, rounded outwards.
                unit = Box.scale//10**6
                lo,hi = v.lo//unit,-(-v.hi//unit)
                hulls[region][i] = (min(lo,prev[0]),max(hi,prev[1])) if prev else (lo,hi)
        else:
            assert d < 20, (low,high)
            stack.extend([(low,mid,d+1,region),(mid,high,d+1,region)])
    return count, signs, depth, hulls


def verify_faces(hulls):
    # Four-dimensional rectangular Bernstein net, degree (2,2,2,2).
    # Coordinates are ordered x,y,a,c; evaluations use denominator 2*10^6.
    scale = 2*10**6
    masks = list(product(product((0,1),repeat=3),product((0,1),repeat=4)))
    pivots = (10,73,97)
    def neg_determinants(x,y,a,c):
        p = (x,y,scale-x-y)
        z = (a,a,scale-2*a-c,c)
        # Across i, the supported selector positions at C are {3},{1,3},{1,2}.
        entries = []
        for alpha,beta in masks:
            A = sum(w*v for w,v in zip(p,alpha))
            B = sum(w*v for w,v in zip(z,beta))
            AB = A*B
            AC = BC = ABC = 0
            for i,js in enumerate(((3,), (1,3), (1,2))):
                for j in js:
                    w = p[i]*z[j]
                    AC += alpha[i]*w
                    BC += beta[j]*w
                    ABC += alpha[i]*beta[j]*w
            cost = 747*BC+647*AC+746*AB-1000*ABC
            entries.append((A,B,cost))
        origin = entries[10]
        delta = [tuple(a-b for a,b in zip(row,origin)) for row in entries]
        A,B,H = delta[73]
        a,b,h = delta[97]
        det = A*b-a*B
        # First control is minus the planar determinant. The rest are
        # minus the 3-by-3 determinants for the inactive rows.
        return [-det]+[(H*b-h*B)*u+(A*h-a*H)*v-det*f
                       for j,(u,v,f) in enumerate(delta) if j not in pivots]

    count = 0
    for hull in hulls:
        nodes = [(2*l,l+h,2*h) for l,h in hull]
        net = {idx:neg_determinants(*(nodes[d][k] for d,k in enumerate(idx)))
               for idx in product(range(3),repeat=4)}
        for axis in range(4):
            old = net
            net = {}
            for idx,values in old.items():
                if idx[axis]!=1:
                    net[idx] = [2*v for v in values]
                else:
                    left = idx[:axis]+(0,)+idx[axis+1:]
                    right = idx[:axis]+(2,)+idx[axis+1:]
                    net[idx] = [4*v-l-h for v,l,h in zip(values,old[left],old[right])]
        assert min(min(row) for row in net.values()) > 0
        count += sum(map(len,net.values()))
    return count


if __name__ == "__main__":
    r = F(16641,56641)
    low,high = root_bracket(r)
    _,p,z = model(Box.of(r),Box.of(low,high))
    assert min(b.lo for b in (*p,*z))>0
    s = 2*r*r-r/2
    h = F(25800,56641)
    v = (3*r*r-3*s+r*z[3])/(2*h**3)
    assert (v-F(99989833339,10**11)).lo>0 and (F(99989833340,10**11)-v).lo>0
    assert plane(p,z) > Box.scale  # score normalization is 1000
    digits = 60
    print("visibility closed enclosure integers over 10^60", v.lo//10**(90-digits),
          -(-v.hi//10**(90-digits)))
    print("pinned sector: 125 strict signs and three interpolated equalities")
    count,signs,depth,hulls = uniform_slab()
    print("slab leaves, endpoint signs, max depth",count,signs,depth)
    print("uniform pinned optimality, positive integer controls", verify_faces(hulls))
