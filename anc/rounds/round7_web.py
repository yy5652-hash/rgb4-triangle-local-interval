"""Two-copy binary web: graph orbits, component factors and reflection blocks."""
from itertools import combinations, permutations, product
from math import prod

EDGES = tuple((a,b) for a,b in combinations(range(6),2) if a//2 != b//2)
BIT = {e: 1<<i for i,e in enumerate(EDGES)}

def edge(a,b):
    return BIT[tuple(sorted((a,b)))]

def submasks(mask):
    sub = mask
    while True:
        yield sub
        if not sub:
            return
        sub = (sub-1)&mask

def orbits():
    maps = []
    for p in permutations(range(3)):
        for flips in product(range(2), repeat=3):
            dest = [2*p[i//2]+((i%2)^flips[i//2]) for i in range(6)]
            maps.append([edge(dest[a],dest[b]) for a,b in EDGES])
    catalog = {}
    indices = [-1]*4096
    for mask in range(4096):
        if indices[mask] >= 0:
            continue
        i = len(catalog)
        group = {sum(v for j,v in enumerate(row) if mask>>j&1) for row in maps}
        for g in group:
            indices[g] = i
        catalog[mask] = group
    return catalog, indices

ORB, INDEX = orbits()
REPS = tuple(ORB)
SIZES = [len(ORB[g]) for g in REPS]

def parts(mask):
    remaining = {e for e in EDGES if mask & BIT[e]}
    result = []
    while remaining:
        start = remaining.pop()
        vertices, group = set(start), {start}
        while joined := {e for e in remaining if vertices.intersection(e)}:
            remaining -= joined
            group |= joined
            vertices.update(v for e in joined for v in e)
        result.append(sum(BIT[e] for e in group))
    return result

SINGLE = edge(0,2)
PAIR = edge(0,2)|edge(0,4)
STAR = edge(0,2)|edge(0,3)
TRI = PAIR|edge(2,4)
FROZEN = tuple(INDEX[k] for k in (SINGLE,PAIR,STAR,TRI))

def moment_row(mask):
    return [sum(1 for g in ORB[rep] if g&mask == mask) for rep in REPS]

def equations(r,m,d,c):
    fixed = dict(zip(FROZEN,(r,m,d,c)))
    rows = [SIZES]
    rhs = [1]
    for i,mask in enumerate(REPS[1:],1):
        ps = parts(mask)
        if i in fixed:
            rows.append(moment_row(mask))
            rhs.append(fixed[i])
        elif len(ps) > 1:
            known = prod(fixed[INDEX[h]] for h in ps if INDEX[h] in fixed)
            free = [h for h in ps if INDEX[h] not in fixed]
            assert len(free) <= 1
            row = moment_row(mask)
            if free:
                row = [a-known*b for a,b in zip(row,moment_row(free[0]))]
            rows.append(row)
            rhs.append(0 if free else known)
    return rows,rhs

def wing_mask(key, edges):
    return sum(e for i,e in enumerate(edges) if key>>i&1)

def full_blocks():
    wings = [[edge(x,v) for v in range(2,6)] for x in (0,1)]
    base = [edge(y,z) for y in (2,3) for z in (4,5)]
    seen = set()
    for anchor in range(16):
        a = wing_mask(anchor,base)
        if INDEX[a] in seen:
            continue
        seen.add(INDEX[a])
        yield [[INDEX[a|wing_mask(i,wings[0])|wing_mask(j,wings[1])]
                for j in range(16)] for i in range(16)]

def small_blocks():
    # Each cross pattern sees one fixed Y and Z. Sum all unused bits.
    for w in (0,1):
        counts = [[[0]*len(REPS) for j in range(4)] for i in range(4)]
        for g in range(4096):
            if bool(g&edge(2,4)) != w:
                continue
            i,j = [int(bool(g&edge(x,2))) + 2*bool(g&edge(x,4)) for x in (0,1)]
            counts[i][j][INDEX[g]] += 1
        yield counts

def double_block():
    wings = [[edge(x,x+2),edge(x,4),edge(x,5),edge(x+2,4),edge(x+2,5)]
             for x in (0,1)]
    counts = [[[0]*len(REPS) for j in range(32)] for i in range(32)]
    for g in range(4096):
        i,j = [sum(1<<k for k,e in enumerate(side) if g&e) for side in wings]
        counts[i][j][INDEX[g]] += 1
    return counts
