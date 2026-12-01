"""Integer orbit counts for a triangle inflated to (2,2,3) copies."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations, product

PARTS = ((0, 1), (2, 3), (4, 5, 6))
CORE = tuple(p[:2] for p in PARTS)
EDGES = tuple((x,y) for p,q in combinations(PARTS,2) for x in p for y in q)
SMALL = tuple((x,y) for p,q in combinations(CORE,2) for x in p for y in q)
TRI = ((0,2),(0,4),(2,4))
EVENTS = tuple((e,) for e in TRI[:2]) + (TRI,)

def bit_indices(smaller, larger):
    return tuple(larger.index(tuple(sorted(e))) for e in smaller)

def project(graph, indices):
    return sum(((graph >> j) & 1) << i for i,j in enumerate(indices))

def classes(edges, parts, orders):
    # A permutation acts on the positions of the set edges in the mask.
    maps = []
    for order in orders:
        for blocks in product(*(permutations(parts[k]) for k in order)):
            trans = dict(zip(sum(parts,()), sum(blocks,())))
            maps.append(bit_indices([(trans[x],trans[y]) for x,y in edges],edges))
    lookup = [-1]*(1 << len(edges))
    orbits = []
    for g in range(len(lookup)):
        if lookup[g] < 0:
            orbit = sorted({project(g,move) for move in maps})
            for h in orbit:
                lookup[h] = len(orbits)
            orbits.append(orbit)
    return orbits, lookup

@cache
def counts():
    orders = ((0,1,2), (1,0,2))
    full, ids = classes(SMALL, CORE, permutations(range(3)))
    rooted, rootids = classes(SMALL, CORE, orders)
    big, _ = classes(EDGES, PARTS, orders)
    assert len(full)==144 and len(big)==1897
    masks = []
    for event in EVENTS:
        used = set(sum(event,()))
        remote = tuple(e for e in EDGES if used.isdisjoint(e))
        masks.append((bit_indices(event,EDGES),bit_indices(remote,EDGES)))
    small_indices = bit_indices(SMALL,EDGES)
    natural = [ids[g[0]] for g in rooted]
    reference = [natural.index(k) for k in natural]
    result = []
    for orbit in big:
        root = Counter()
        events = [Counter() for _ in masks]
        for g in orbit:
            root[rootids[project(g,small_indices)]] += 1
            for table,(event,remote) in zip(events,masks):
                table[project(g,remote),project(g,event)] += 1
        equations = {}
        for j, k in enumerate(reference):
            if j!=k and (root[j] or root[k]):
                equations[j] = root[j]*len(rooted[k])-root[k]*len(rooted[j])
        result.append((len(orbit), equations, events))
    return full, result

def row_counts(entry):
    """Each row is (constant coefficient, parameter coefficient) in counts."""
    _, eq, events = entry
    out = {('sym', j):(v,0) for j,v in eq.items() if v}
    for k,table in enumerate(events):
        patterns = defaultdict(Counter)
        for (b,a),v in table.items():
            patterns[b][a] = v
        for b,vals in patterns.items():
            mass = sum(vals.values())
            if k < 2:
                out['mean', k,b] = (vals[1], -mass)
            else:
                for i in (3,5,6):
                    out['cap',i,b] = (-vals[i], mass)
                out['budget',b] = (-sum(max(0,i.bit_count()-1)*v for i,v in vals.items()), mass)
    return out

if __name__=='__main__':
    full, big = counts()
    print(len(full),'core orbits;',len(big),'larger orbits;',sum(e[0] for e in big),'labelled arrays')
