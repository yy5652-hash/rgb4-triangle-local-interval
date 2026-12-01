"""Exact check of the local model at u = 21/sqrt(562) in explicit number fields.

No computer algebra system is used.  Arithmetic is done with Python Fractions in
  * Q(sqrt 562) for the Born probabilities (they turn out to be rational), and
  * the tower L = K(w), K = Q(c), c^3 = 3, w^2 = Delta in K, for the source weights.
A formal identity in L implies the same identity between real numbers, because
c -> 3^(1/3) and w -> sqrt(Delta) (Delta > 0 is proved below) defines a ring
homomorphism from Q[c, w]/(c^3 - 3, w^2 - Delta) to the reals.

Signs of elements of K are decided rigorously by rational interval arithmetic
with c in [lo, hi], lo^3 < 3 < hi^3.

Conventions (as in the paper): source i joins party i and party i+1 (mod 3) and
emits (|01> + |10>)/sqrt 2; it sends bit d_i to party i+1 and 1 - d_i to party i.
Party i measures the ordered pair (qubit from source i-1, qubit from source i) in
the basis 0 = |00>, 1 = chi0 = u|01> + v|10>, 2 = chi1 = v|01> - u|10>, 3 = |11>.
The mirror convention (ordered pair reversed) is checked as well.
"""

from fractions import Fraction as F
from itertools import product
import sys


# ---------------------------------------------------------------- Q(sqrt 562)
class Q562:
    """x + y*sqrt(562) with rational x, y."""
    N = 562

    def __init__(self, x, y=0):
        self.x, self.y = F(x), F(y)

    def __add__(self, o):
        o = o if isinstance(o, Q562) else Q562(o)
        return Q562(self.x + o.x, self.y + o.y)

    __radd__ = __add__

    def __mul__(self, o):
        o = o if isinstance(o, Q562) else Q562(o)
        return Q562(self.x * o.x + self.N * self.y * o.y, self.x * o.y + self.y * o.x)

    __rmul__ = __mul__


# ---------------------------------------------------------------- K = Q(c), c^3 = 3
class K:
    def __init__(self, v):
        v = tuple(F(t) for t in v)
        assert len(v) == 3
        self.v = v

    @staticmethod
    def of(q):
        return K((q, 0, 0))

    def __add__(self, o):
        o = o if isinstance(o, K) else K.of(o)
        return K(tuple(a + b for a, b in zip(self.v, o.v)))

    __radd__ = __add__

    def __neg__(self):
        return K(tuple(-a for a in self.v))

    def __sub__(self, o):
        return self + (-(o if isinstance(o, K) else K.of(o)))

    def __rsub__(self, o):
        return K.of(o) - self

    def __mul__(self, o):
        o = o if isinstance(o, K) else K.of(o)
        p = [F(0)] * 5
        for i, a in enumerate(self.v):
            for j, b in enumerate(o.v):
                p[i + j] += a * b
        # c^3 = 3, c^4 = 3c
        return K((p[0] + 3 * p[3], p[1] + 3 * p[4], p[2]))

    __rmul__ = __mul__

    def matrix(self):
        cols = [(self * K(e)).v for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
        return [[cols[j][i] for j in range(3)] for i in range(3)]

    def inv(self):
        m = self.matrix()
        aug = [row[:] + [F(int(i == k)) for k in range(3)] for i, row in enumerate(m)]
        for col in range(3):
            piv = next(r for r in range(col, 3) if aug[r][col] != 0)
            aug[col], aug[piv] = aug[piv], aug[col]
            pv = aug[col][col]
            aug[col] = [t / pv for t in aug[col]]
            for r in range(3):
                if r != col and aug[r][col] != 0:
                    f = aug[r][col]
                    aug[r] = [a - f * b for a, b in zip(aug[r], aug[col])]
        x = K(tuple(aug[i][3] for i in range(3)))
        assert (self * x).v == (1, 0, 0)
        return x

    def __truediv__(self, o):
        o = o if isinstance(o, K) else K.of(o)
        return self * o.inv()

    def __eq__(self, o):
        o = o if isinstance(o, K) else K.of(o)
        return self.v == o.v

    def is_zero(self):
        return all(t == 0 for t in self.v)

    def sign(self):
        """Rigorous sign of the real number x0 + x1*3^(1/3) + x2*3^(2/3)."""
        if self.is_zero():
            return 0
        lo, hi = F(1), F(2)
        assert lo ** 3 < 3 < hi ** 3
        for _ in range(400):
            mid = (lo + hi) / 2
            if mid ** 3 < 3:
                lo = mid
            else:
                hi = mid
            a = b = F(0)
            for k, x in enumerate(self.v):
                e1, e2 = x * lo ** k, x * hi ** k  # c > 0, so c^k lies in [lo^k, hi^k]
                a += min(e1, e2)
                b += max(e1, e2)
            if a > 0:
                return 1
            if b < 0:
                return -1
        raise RuntimeError("sign not decided")

    def enclose(self, digits=12):
        lo, hi = F(1), F(2)
        while hi - lo > F(1, 10 ** (digits + 4)):
            mid = (lo + hi) / 2
            if mid ** 3 < 3:
                lo = mid
            else:
                hi = mid
        vals = [sum(x * t ** k for k, x in enumerate(self.v)) for t in (lo, hi)]
        return min(vals), max(vals)


# ---------------------------------------------------------------- L = K(w), w^2 = D
class L:
    D = None  # set below

    def __init__(self, x, y=None):
        self.x = x if isinstance(x, K) else K.of(x)
        self.y = y if y is not None else K.of(0)

    def __add__(self, o):
        o = o if isinstance(o, L) else L(o)
        return L(self.x + o.x, self.y + o.y)

    __radd__ = __add__

    def __sub__(self, o):
        o = o if isinstance(o, L) else L(o)
        return L(self.x - o.x, self.y - o.y)

    def __rsub__(self, o):
        return L(o) - self

    def __mul__(self, o):
        o = o if isinstance(o, L) else L(o)
        return L(self.x * o.x + self.y * o.y * L.D, self.x * o.y + self.y * o.x)

    __rmul__ = __mul__

    def is_zero(self):
        return self.x.is_zero() and self.y.is_zero()


def fmt(interval):
    """Approximate display of an enclosed value (not an interval claim)."""
    lo, hi = interval
    return "\u2248 %.12f" % float((lo + hi) / 2)


# ---------------------------------------------------------------- the model
def build_model():
    r = F(121, 562)                      # r = v^2 = 1 - u^2
    uv = F(231, 562)                     # u v = 21*11/562
    assert uv ** 2 == (1 - r) * r
    T = 3 * r * r - 2 * uv ** 3
    assert T == F(3993, 22188041) == F(3 * 11 ** 3, 281 ** 3)
    c = K((0, 1, 0))
    h = F(11, 281) * c                   # h = 11 * 3^(1/3) / 281, the real cube root of T
    assert (h * h * h) == T
    p = (r - h * h) * F(1, 2)            # p = a b
    s = K.of(2 * r * r - T) / p          # s = a + b
    Delta = s * s - 4 * p
    L.D = Delta
    w = L(K.of(0), K.of(1))              # w = sqrt(Delta)
    a = (L(s) + w) * L(F(1, 2))
    b = (L(s) - w) * L(F(1, 2))
    hL = L(h)
    # defining relations
    assert (a * b - L(p)).is_zero() and (a + b - L(s)).is_zero()
    assert (L(2) * a * b + hL * hL - L(r)).is_zero(), "edge moment"
    assert (a * b * (a + b) + hL * hL * hL - L(2 * r * r)).is_zero(), "path moment"
    assert (hL * hL * hL - L(T)).is_zero(), "triangle moment"
    iso = 1 - s - h
    signs = {"h": h.sign(), "p": p.sign(), "s": s.sign(), "Delta": Delta.sign(),
             "1-s-h": iso.sign()}
    assert all(v == 1 for v in signs.values()), signs
    assert 0 < r < F(1, 4)
    # a, b are the two real roots of z^2 - s z + p with s, p, Delta > 0: both positive.
    print("r = 121/562, u^2 = 441/562, uv = 231/562, T = h^3 = 3*11^3/281^3")
    print("h = 11*3^(1/3)/281", fmt(h.enclose()), "(approximation)")
    print("p = ab", fmt(p.enclose()), " s = a+b", fmt(s.enclose()), "(approximations)")
    print("Delta = s^2-4p", fmt(Delta.enclose()), " 1-s-h", fmt(iso.enclose()), "(approximations)")
    print("s exactly:", s.v, "(coefficients of 1, c, c^2)")
    print("p exactly:", p.v)
    print("signs proved:", ", ".join("%s>0" % k for k in signs))
    half = F(1, 2)
    weights = [a * L(half), b * L(half), L(h * half), L(iso * half),   # direction 0: A B H I
               L(F(1, 4)), L(r), L(F(1, 4) - r)]                       # direction 1: D E F
    return r, weights


def response(left, right):
    """Deterministic output of a party reading (left source state, right source state)."""
    d0l, d0r = left < 4, right < 4
    if d0l and not d0r:
        return 0                       # directions (0,1): |00>
    if d0r and not d0l:
        return 3                       # directions (1,0): |11>
    if d0l:                            # both direction 0
        return 2 if (left, right) in {(0, 1), (1, 0), (2, 2)} else 1
    return 1 if (left, right) == (4, 5) else 2   # both direction 1: chi0 only on (D,E)


def born(outputs, mirror=False):
    s562 = Q562(0, 1)
    u = Q562(0, F(21, 562))            # 21/sqrt(562) = 21*sqrt(562)/562
    v = Q562(0, F(11, 562))
    vec = {0: {(0, 0): Q562(1)},
           1: {(0, 1): u, (1, 0): v},
           2: {(0, 1): v, (1, 0): Q562(-1) * u},
           3: {(1, 1): Q562(1)}}
    amp = Q562(0)
    for d in product((0, 1), repeat=3):
        term = Q562(1)
        for i in range(3):
            pair = (d[i - 1], 1 - d[i])          # (from source i-1, from source i)
            if mirror:
                pair = pair[::-1]
            term = term * vec[outputs[i]].get(pair, Q562(0))
        amp = amp + term
    sq = amp * amp
    assert sq.y == 0, "Born probability not rational"
    return sq.x / 8                              # amplitude of each term is 1/sqrt(8)


def classical(weights, resp, mirror=False):
    table = {o: L(0) for o in product(range(4), repeat=3)}
    for e in product(range(7), repeat=3):
        out = []
        for i in range(3):
            left, right = e[i - 1], e[i]
            out.append(resp(right, left) if mirror else resp(left, right))
        w = weights[e[0]] * weights[e[1]] * weights[e[2]]
        table[tuple(out)] = table[tuple(out)] + w
    return table


def compare(weights, resp, mirror=False):
    table = classical(weights, resp, mirror)
    bad, nonzero, total_b, total_c = [], 0, F(0), L(0)
    for o in product(range(4), repeat=3):
        pb = born(o, mirror)
        total_b += pb
        total_c = total_c + table[o]
        nonzero += pb != 0
        if not (table[o] - L(pb)).is_zero():
            bad.append(o)
    return bad, nonzero, total_b, total_c


def main():
    r, weights = build_model()
    total_w = L(0)
    for wt in weights:
        total_w = total_w + wt
    assert (total_w - L(1)).is_zero()
    bad, nonzero, tb, tc = compare(weights, response)
    assert tb == 1 and (tc - L(1)).is_zero()
    print("standard convention: %d of 64 ordered outputs differ; %d Born cells nonzero; "
          "Born sum = %s" % (len(bad), nonzero, tb))
    assert not bad
    bad_m, nonzero_m, tb_m, _ = compare(weights, response, mirror=True)
    print("mirror convention (pair read in reverse order, model mirrored): %d of 64 differ; "
          "%d nonzero" % (len(bad_m), nonzero_m))
    assert not bad_m and tb_m == 1
    # Negative controls: the checker must reject altered models.
    def wrong1(left, right):
        out = response(left, right)
        if (left, right) == (2, 2):
            return 1
        return out
    def wrong2(left, right):
        if (left, right) == (5, 4):
            return 1
        return response(left, right)
    for name, resp in (("drop HH from chi1 rule", wrong1), ("add (E,D) to chi0 rule", wrong2)):
        bad_x, _, _, _ = compare(weights, resp)
        print("negative control '%s': %d of 64 cells differ (rejected)" % (name, len(bad_x)))
        assert bad_x
    print("RESULT: exact agreement on all 64 ordered outputs over 7^3 = 343 hidden triples; "
          "all seven source weights positive.")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("run without -O")
    main()
