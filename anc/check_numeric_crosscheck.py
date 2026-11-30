"""Independent high-precision cross-check (mpmath, 60 digits).

The Born law is computed from the explicit six-qubit state vector (tensor product of
three Bell pairs) and product projectors, not from the reduced amplitude formula used in
the other scripts.  The model weights are computed from the closed formulas for a
general r.  This is a sanity check, not part of the proof; the proof is exact
(check_witness_field.py, check_interval_symbolic.py).
"""

import sys
from itertools import product

import mpmath as mp

mp.mp.dps = 60


def response(left, right):
    d0l, d0r = left < 4, right < 4
    if d0l and not d0r:
        return 0
    if d0r and not d0l:
        return 3
    if d0l:
        return 2 if (left, right) in {(0, 1), (1, 0), (2, 2)} else 1
    return 1 if (left, right) == (4, 5) else 2


def model_weights(r):
    u, v = mp.sqrt(1 - r), mp.sqrt(r)
    T = 3 * r ** 2 - 2 * (u * v) ** 3
    if abs(T) < mp.mpf(10) ** -55:
        T = mp.mpf(0)          # endpoint: T vanishes exactly at u0
    if T < 0:
        return None, T
    h = mp.cbrt(T)
    p = (r - h ** 2) / 2
    s = (2 * r ** 2 - T) / p
    disc = s ** 2 - 4 * p
    a, b = (s + mp.sqrt(disc)) / 2, (s - mp.sqrt(disc)) / 2
    w = [a / 2, b / 2, h / 2, (1 - s - h) / 2, mp.mpf(1) / 4, r, mp.mpf(1) / 4 - r]
    return w, T


def born_table(r):
    u, v = mp.sqrt(1 - r), mp.sqrt(r)
    # qubit 2k and 2k+1 belong to source k; qubit 2k -> party k (right slot),
    # qubit 2k+1 -> party k+1 (left slot).  State (|01>+|10>)/sqrt2 on each pair.
    psi = {}
    for d in product((0, 1), repeat=3):
        bits = [0] * 6
        for k in range(3):
            bits[2 * k], bits[2 * k + 1] = 1 - d[k], d[k]
        psi[tuple(bits)] = 1 / mp.sqrt(8)
    basis = [{(0, 0): 1}, {(0, 1): u, (1, 0): v}, {(0, 1): v, (1, 0): -u}, {(1, 1): 1}]
    table = {}
    for o in product(range(4), repeat=3):
        amp = mp.mpf(0)
        for bits, c in psi.items():
            t = c
            for i in range(3):
                left = bits[(2 * (i - 1) + 1) % 6]
                right = bits[2 * i]
                t *= basis[o[i]].get((left, right), 0)
            amp += t
        table[o] = amp ** 2
    return table


def model_table(w):
    table = {o: mp.mpf(0) for o in product(range(4), repeat=3)}
    for e in product(range(7), repeat=3):
        o = tuple(response(e[i - 1], e[i]) for i in range(3))
        table[o] += w[e[0]] * w[e[1]] * w[e[2]]
    return table


def main():
    x = mp.findroot(lambda t: 4 * t ** 3 + 9 * t - 9, 0.785)
    r0 = 1 - x
    r1 = mp.mpf(121) / 562
    points = [("endpoint u0", r0), ("midpoint in r", (r0 + r1) / 2), ("witness 21/sqrt562", r1)]
    for name, r in points:
        w, T = model_weights(r)
        assert min(w) >= -mp.mpf(10) ** -50
        B, M = born_table(r), model_table(w)
        err = max(abs(B[o] - M[o]) for o in B)
        nz = sum(1 for o in B if B[o] > mp.mpf(10) ** -40)
        print("%-20s u = %s  min weight = %s  max |model - Born| = %s  nonzero cells = %d  sum = %s"
              % (name, mp.nstr(mp.sqrt(1 - r), 15), mp.nstr(min(w), 6), mp.nstr(err, 3), nz,
                 mp.nstr(sum(B.values()), 20)))
        assert err < mp.mpf(10) ** -50
    # Just above u0 the triangle moment T is negative, so the construction stops at u0.
    _, T = model_weights(r0 - mp.mpf(10) ** -6)
    print("at r = r0 - 1e-6 (u slightly above u0): T = %s < 0, model undefined" % mp.nstr(T, 6))
    assert T < 0
    print("RESULT: numerical agreement to better than 1e-50 at all three points.")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("run without -O")
    main()
