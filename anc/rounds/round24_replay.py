"""Independent endpoint signs and direct amplitude/64-channel-branch replay."""

from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import product
from math import prod
from collections import Counter


getcontext().prec = 92
z = F(1015453, 1562500)
R = z*z / (1 + z*z)
y = 1 - 2*R
v0 = F(199999999, 200000000)


def sign(z):
    return (z > 0) - (z < 0)


def radical_sign(r, v):
    """Expand the squared threshold as A+B sqrt(y/x), then compare integers."""
    x = 1 - 2*r
    assert 0 < y <= x < 1
    left = v*v * (1-x*x)**3 * (1+y*y)**2
    right = v0*v0 * (1-y*y)**3 * (1+x*x)**2
    A = left * (1+y**3*x) - right * (1+y*x**3)
    B = 2*x * (left*y-right*x)
    if not A or not B or sign(A) == sign(B):
        return sign(A or B)
    return sign(A) * sign(x*A*A-y*B*B)


def schedules():
    # Subdivide each edge twice. Check every chronological order independently.
    words = [()]
    for _ in range(6):
        words = [word + (i,) for word in words for i in range(3) if word.count(i) < 2]
    assert len(words) == 90
    for x, multiplier in ((F(2, 5), F(3, 4)), (F(6, 7), F(1, 3))):
        products = {}
        for word in words:
            b = [x]*3
            retained = F(1)
            for i in word:
                j = (i+1) % 3
                before = 1+b[i]*b[j]
                b[i] *= multiplier
                b[j] *= multiplier
                retained *= (1+b[i]*b[j])/before
            products[word] = retained
        a = multiplier**2
        grouped = (1+a**3*x*x)*(1+a**4*x*x)/((1+x*x)*(1+a*x*x))
        assert max(products.values()) == grouped
    print("180 exact comparisons across schedules passed")


def referee_barrier(r):
    x = 1-2*r
    k_in = (2*F(25800, 56641))**3
    k_out = (2*z/(1+z*z))**3
    assert k_in**2 == (1-x*x)**3 and k_out**2 == (1-y*y)**3
    assert k_in*(y/x)**3 > (1+x*x)*x*x
    bound = k_in / k_out / (1 + 3*y*(x-y)/(1+x*x))
    assert bound < F(984326, 10**6) < F(989, 1000)
    assert F(47, 160) <= R <= F(149, 500)
    print(f"Monotone-path upper bound at the referee point {number(bound):.55f}")


def number(q):
    return D(q.numerator) / D(q.denominator)


def amplitudes(x, visibility):
    roots = [(((1+k)/2).sqrt(), ((1-k)/2).sqrt()) for k in x]
    waves = {}
    for edges in product((0, 1), repeat=3):
        qubits = [[0, 0] for _ in x]
        for i, flag in enumerate(edges):
            qubits[i][1] = flag
            qubits[(i+1)%3][0] = 1-flag
        state = []
        for (l, r), (u, v) in zip(qubits, roots):
            if l == r:
                state.append((1, 0, 0, 0) if l == 0 else (0, 0, 0, 1))
            else:
                state.append((0, u, v, 0) if l == 0 else (0, v, -u, 0))
        for obs in product(range(4), repeat=3):
            waves.setdefault(obs, []).append(prod(s[o] for s, o in zip(state, obs)))
    result = {}
    for obs, amp in waves.items():
        incoherent = sum(s*s for s in amp)
        result[obs] = (incoherent + visibility*(sum(amp)**2-incoherent))/8
    return result


def full_law(r, a, v):
    x = 1-2*number(r)
    bias = [x]*3
    old = amplitudes(bias, v)
    probabilities = []
    retention = D(1)
    edges = ((0, 1), (1, 2), (2, 0))
    for i, j in edges:
        p = bias[i]*bias[j]
        bias[i] *= a
        bias[j] *= a
        reset = (p-bias[i]*bias[j])/(1+p)
        flip = (1-reset-a)/2
        probabilities.append((1-reset-flip, flip, reset/2, reset/2))
        retention *= 1-reset
    expected_v = v*retention*((1-x*x)/(1-bias[0]**2)).sqrt()**3
    out = Counter()
    for moves in product(range(4), repeat=3):
        weight = prod(probs[m] for m, probs in zip(moves, probabilities))
        for obs, mass in old.items():
            dest = list(obs)
            for (i, j), m in zip(edges, moves):
                for site in (i, j):
                    if dest[site] in (1, 2):
                        if m == 1:
                            dest[site] = 3-dest[site]
                        if m >= 2:
                            dest[site] = 1+int((m == 2) == (site == j))
            out[tuple(dest)] += weight*mass
    born = amplitudes(bias, expected_v)
    error = max(abs(out[k]-value) for k, value in born.items())
    assert len(out) == 64 and error < D('1e-85')
    return expected_v, error


if __name__ == "__main__":
    lo = F("0.2969415793515269858757362512622306890648639249881158290")
    hi = lo + F(1, 10**55)
    assert radical_sign(lo, 1) == -1 and radical_sign(hi, 1) == 1
    assert radical_sign(R-F(9, 10**10), 1-F(1, 2500000000)) == 1
    referee = F(16641, 56641)
    assert radical_sign(referee, 1) == -1
    print("Both 55-place endpoint signs, noisy strip and referee-point sign passed")
    schedules()
    referee_barrier(referee)
    for r, a, v in ((referee, (number(y)/(1-2*number(referee))).sqrt(), D(1)),
                    (hi, (number(y)/(1-2*number(hi))).sqrt(), D(1)),
                    (F(1, 7), D('0.625'), D('0.91'))):
        transported, error = full_law(r, a, v)
        print(f"64 Born cells, transferred visibility {transported:.56f}, max error {error:.2E}")
