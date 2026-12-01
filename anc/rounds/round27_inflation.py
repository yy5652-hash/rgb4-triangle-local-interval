"""Exact feasibility certificate for the referee-point parity companion."""
from itertools import permutations, product
from fractions import Fraction as F
from math import gcd, lcm


def geometry(sizes, exchange_parties):
    """Output A sees sources 1,2, and analogously for B and C."""
    nodes = [tuple(None if j == i else value[j] for j in range(3))
             for i in range(3) for value in product(
                 *(range(1 if j == i else sizes[j]) for j in range(3)))]
    group = []
    for perm in permutations(range(3)):
        if any(sizes[j] != sizes[perm[j]] for j in range(3)):
            continue
        if not exchange_parties and perm != (0, 1, 2):
            continue
        for flips in product(*(permutations(range(n)) for n in sizes)):
            mapping = []
            for node in nodes:
                target = tuple(None if node[j] is None else flips[j][node[j]] for j in perm)
                mapping.append(1 << nodes.index(target))
            group.append(mapping)
    return nodes, group


def orbits(n, group):
    """Generate masks by cardinality-independent enumeration of all output bits."""
    limit = 1 << n
    remaining = bytearray([1]) * limit
    representatives, canonical = [], [None] * limit
    for mask in range(limit):
        if not remaining[mask]:
            continue
        indices = [i for i in range(n) if mask >> i & 1]
        orbit = sorted({sum(p[i] for i in indices) for p in group})
        for v in orbit:
            remaining[v] = 0
            canonical[v] = mask
        representatives.append((mask, orbit))
    return representatives, canonical


def observable_factors(mask, nodes):
    """Return each connected component having at most one copy of every incident source."""
    remaining = {i for i in range(len(nodes)) if mask >> i & 1}
    while remaining:
        component = {remaining.pop()}
        while True:
            neighbors = {i for i in remaining if any(
                any(x is not None and x == y for x, y in zip(nodes[i], nodes[j]))
                for j in component)}
            if not neighbors:
                break
            remaining -= neighbors
            component |= neighbors
        used = [nodes[i] for i in component]
        if all(len({u[j] for u in used if u[j] is not None}) <= 1 for j in range(3)):
            yield len(used), mask ^ sum(1 << i for i in component)


BASIS = (
    6,7,26,31,48,51,90,122,241,246,255,336,338,339,346,362,378,447,496,498,1008,
    1051,1075,1084,1102,1114,1130,1139,1143,1228,1240,1267,1352,1354,1356,1358,
    1359,1369,1371,1392,1394,1400,1402,1412,1435,1463,1480,1484,1496,1508,1510,
    1984,1985,1988,1990,1996,2000,2001,3199,3270,3392,3394,3399,3426,3434,3440,
    3441,3457,3477,3519,3520,3552,4032,5214,5215,5360,5363,5392,5400,5401,5412,
    5414,5418,5464,5465,5474,5492,5539,5545,5547,5551,5908,5968,5976,5984,6000,
    6241,6251,6440,6452,6456,6460,6522,6650,6928,6930,6936,6960,6964,6972,6994,
    7003,7030,7382,7528,8000,8001,15866,16383,21840,21841,21848,21849,21860,21861,
    21939,22001,22525,22904,22907,22960,22995,23515,24056,28080,28136,28624,
    28626,28656,32248,65535,
)


def solve_integer(rows):
    """Fraction-free elimination with exact row pivoting, followed by back substitution."""
    n = len(rows)
    a = [row.copy() for row in rows]
    previous = 1
    for k in range(n-1):
        pivot_row = next(i for i in range(k,n) if a[i][k])
        a[k], a[pivot_row] = a[pivot_row], a[k]
        pivot = a[k][k]
        for i in range(k+1,n):
            mul = a[i][k]
            for j in range(k+1,n+1):
                a[i][j] = (a[i][j]*pivot - mul*a[k][j]) // previous
            a[i][k] = 0
        previous = pivot
    weights = [F(0)]*n
    for i in reversed(range(n)):
        weights[i] = (a[i][-1]-sum(a[i][j]*weights[j] for j in range(i+1,n)))/F(a[i][i])
    return weights


def replay_atoms(nodes, orbit_of, weights, moments):
    """Expand all assignments, then sum their masses directly for each subset of bits."""
    n = len(nodes)
    total = 1 << n
    normalizer = 100000*total
    by_orbit = [w/len(orbit_of[col]) for col,w in zip(BASIS,weights)]
    unit = lcm(*(w.denominator for w in by_orbit))
    mass = [unit]*total
    for col,extra in zip(BASIS,by_orbit):
        gain = int(extra*unit)
        for atom in orbit_of[col]:
            mass[atom] += gain
    assert sum(mass)==unit*normalizer and min(mass)==unit
    for bit in range(n):
        step = 1 << bit
        for base in range(0,total,2*step):
            for i in range(base,base+step):
                mass[i] += mass[i+step]
    # Build marginals directly by embedding subsets of a single original triangle.
    tests = set()
    for original in product(range(3),range(2),range(2)):
        for stations in range(1,8):
            around = [tuple(None if j==i else original[j] for j in range(3))
                      for i in range(3) if stations>>i&1]
            m = sum(1<<nodes.index(node) for node in around)
            occupied = {(j,u) for node in around for j,u in enumerate(node) if u is not None}
            free = sum(1<<i for i,node in enumerate(nodes)
                       if all((j,u) not in occupied for j,u in enumerate(node) if u is not None))
            rest = free
            while True:
                tests.add((m,rest))
                if not rest:
                    break
                rest = (rest-1)&free
    for m,rest in tests:
        num,den = moments[m.bit_count()].as_integer_ratio()
        assert den*mass[m|rest] == num*mass[rest]
    return len(tests)


def verify():
    r, h = F(16641,56641), 2*F(25800,56641)**3
    # Per-word probabilities are indexed by their Hamming weight.
    cells = [F(x,363431638765442) for x in
             (68522499325442,90711374337279,6710982480000,2642068988163)]
    moments = (1, cells[1]+2*cells[2]+cells[3], cells[2]+cells[3], cells[3])
    assert cells[0]+3*cells[1]+3*cells[2]+cells[3] == 1
    assert moments[1:] == (r, 2*r*r-r/2, h-3*r/2+3*r*r)

    nodes, group = geometry((3,2,2), True)
    n = len(nodes)
    reps, canonical = orbits(n,group)
    features = {}
    for m, orbit in reps:
        if m == 0 or any(observable_factors(m,nodes)):
            features[m] = (len(orbit), [sum((col & v) == v for v in orbit) for col in BASIS])
    # A non-injectable remainder can still occur in an observable-factor equation.
    orbit_of = dict(reps)
    rows = [[1]*len(BASIS) + [99999*(1<<n)]]
    all_rows = []
    for m, _ in reps:
        for order, (degree, rest) in enumerate(observable_factors(m,nodes)):
            b = canonical[rest]
            if b not in features:
                orb = orbit_of[b]
                features[b] = (len(orb), [sum((col & v) == v for v in orb) for col in BASIS])
            u, counts = features[m]
            v, tails = features[b]
            num, den = moments[degree].as_integer_ratio()
            row = [den*v*x-num*u*y for x,y in zip(counts,tails)]
            row.append(-u*v*(den*(1<<(n-m.bit_count()))-num*(1<<(n-b.bit_count()))))
            divisor = gcd(*row)
            row = [value//divisor for value in row]
            if order == 0:
                rows.append(row)
            all_rows.append(row)
    assert (len(BASIS),len(rows),len(reps)) == (141,141,1897)
    weights = solve_integer(rows)
    assert min(weights)>0 and sum(weights)==rows[0][-1]
    for row in all_rows:
        assert sum(c*w for c,w in zip(row,weights))==row[-1]
    tests = replay_atoms(nodes,orbit_of,weights,moments)
    print('PASS: direct atom-sum replay of',tests,'labeled marginal equations')
    print('PASS: 65536 events, 1897 orbits, 141 positive extra weights,',
          len(all_rows),'observable-factor equalities; atom floor 1/6553600000')


if __name__ == '__main__':
    verify()
