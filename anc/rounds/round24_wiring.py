"""Exact rational certificate for the RGB4 endpoint-pair wiring."""

from fractions import Fraction as F
from itertools import product
from math import prod


R = F(1031144795209, 3472551045209)
TARGET = 1 - 2 * R
THRESHOLD = 1 - F(1, 200000000)
EDGES = ((1, 2), (2, 0), (0, 1))
OUTCOMES = tuple(product(range(4), repeat=3))  # 0, 1_0, 1_1, 2


def born_table(bias, contrast):
    """Diagonal histories in the measurement basis, plus their cross term."""
    cells = {obs: F(0) for obs in OUTCOMES}
    for history in product(range(2), repeat=3):
        weights = []
        for i, x in enumerate(bias):
            bits = (history[i - 1], 1 - history[i])
            if bits == (0, 0):
                weights.append((1, 0, 0, 0))
            elif bits == (1, 1):
                weights.append((0, 0, 0, 1))
            else:
                z = x if bits == (0, 1) else -x
                weights.append((0, (1 + z) / 2, (1 - z) / 2, 0))
        for obs in OUTCOMES:
            cells[obs] += F(prod(weights[i][j] for i, j in enumerate(obs)), 8)
    for obs in product((1, 2), repeat=3):
        cells[obs] += (-1) ** obs.count(2) * contrast / 32
    assert min(cells.values()) >= 0 and sum(cells.values()) == 1
    return cells


def apply_edge(cells, edge, keep, flip, reset):
    transformed = dict.fromkeys(OUTCOMES, F(0))
    b, c = edge
    maps = [
        ((1, 2), (1, 2), keep),
        ((2, 1), (2, 1), flip),
        ((1, 1), (2, 2), reset / 2),
        ((2, 2), (1, 1), reset / 2),
    ]
    for obs, mass in cells.items():
        for mb, mc, weight in maps:
            pair = list(obs)
            for i, mapping in ((b, mb), (c, mc)):
                if obs[i] in (1, 2):
                    pair[i] = mapping[obs[i] - 1]
            transformed[tuple(pair)] += mass * weight
    return transformed


def test_tables():
    cases = [
        ((F(2, 5),) * 3, F(3, 4)),
        ((F(1, 4), F(3, 8), F(5, 12)), F(1, 2)),
        ((F(0), F(4, 5), F(1, 2)), F(0)),
    ]
    checks = 0
    dual_checks = 0
    for original, start_contrast in cases:
        for a in (F(0), F(1, 7), F(3, 4), F(999, 1000), F(1)):
            x = list(original)
            contrast = start_contrast
            cells = born_table(x, contrast)
            for b, c in EDGES:
                i = 3 - b - c
                p = x[b] * x[c]
                alpha = (1 + a * a * p) / (1 + p)
                keep, flip, reset = (alpha + a) / 2, (alpha - a) / 2, 1 - alpha
                assert min(keep, flip, reset) >= 0 and keep + flip + reset == 1
                cells = apply_edge(cells, (b, c), keep, flip, reset)
                if contrast >= (1 + p) * x[i] * max(x[b], x[c]):
                    rules = ((1, 0), (-1, 0), (0, 1), (0, -1))
                    for (l, m), (n, z) in product(rules, repeat=2):
                        pair = l*n*p + m*z
                        triple = l*n*contrast + l*z*x[i]*x[b] + m*n*x[i]*x[c]
                        assert (1 + p)*triple <= (1 + pair)*contrast
                        dual_checks += 1
                contrast *= alpha
                x[b] *= a
                x[c] *= a
                assert cells == born_table(x, contrast)
                checks += len(cells)
    print(f"Exact four-output cell comparisons: {checks}; one-edge dual tests: {dual_checks}")


def target_difference(a, visibility=F(1)):
    """Squared visibility at the recovered Round 20 target, minus its threshold squared."""
    x = TARGET / a**2
    retention = prod((1 + a**(j + 2)*x*x) / (1 + a**j*x*x) for j in range(3))
    return visibility**2 * retention**2 * ((1 - x*x)/(1 - TARGET**2))**3 - THRESHOLD**2


def r_of(a):
    return (1 - TARGET / a**2) / 2


def decimal_floor(value, digits):
    return value.numerator * 10**digits // value.denominator


def fixed(integer, digits):
    return f"{integer // 10**digits}.{integer % 10**digits:0{digits}d}"


def endpoint():
    left, right = F(999, 1000), F(1)
    assert target_difference(left) < 0 < target_difference(right)
    for _ in range(210):
        mid = (left + right) / 2
        if target_difference(mid) < 0:
            left = mid
        else:
            right = mid
    digits = 55
    for name, low, high in (("r24", r_of(left), r_of(right)),
                            ("gain in r", R-r_of(right), R-r_of(left))):
        k = decimal_floor(low, digits)
        assert k == decimal_floor(high, digits)
        print(f"{name} strictly between {fixed(k, digits)} and {fixed(k+1, digits)}")
    # A rational slope with r(a) left of the claimed horizontal noisy strip.
    a = 1 - F(2217, 10**12)
    assert r_of(a) < R - F(9, 10**10)
    assert target_difference(a, 1-F(1, 2500000000)) > 0
    print("Noisy strip verified with rational a =", a)


if __name__ == "__main__":
    test_tables()
    endpoint()
