import ast
from fractions import Fraction as F
from itertools import permutations, product
from math import lcm
from pathlib import Path

import numpy as np

archive = ast.parse(Path("round19_certificates.py").read_text())
[certificates] = [
    ast.literal_eval(stmt.value) for stmt in archive.body
    if isinstance(stmt, ast.Assign) and stmt.targets[0].id == "COVER"
]

def equivalents(gate):
    for rows, cols in product(permutations(range(3)), repeat=2):
        for transpose in (False, True):
            out = 0
            for i, j in product(range(3), repeat=2):
                bit = (gate >> (3 * rows[i] + cols[j])) & 1
                out |= bit << (3 * j + i if transpose else 3 * i + j)
            yield out

assert len(certificates) == 26
assert set().union(*(set(equivalents(g)) for g in certificates)) == set(range(512))
l, u = F(16641, 56641), F(149, 500)
root = F(25800, 56641)
assert root**2 == l * (1 - l) and l < u < F(1, 2)
assert root > F(9, 20) and 1 - 2*u > F(2, 5)
bits = list(product(range(2), repeat=3))
grid = 10**10
E = np.eye(3, dtype=np.int64)
nodes = np.stack([2*E[0], 2*E[1], 2*E[2],
                  E[0]+E[1], E[0]+E[2], E[1]+E[2]])
convert = np.array([[2, 0, 0, 0, 0, 0], [0, 2, 0, 0, 0, 0], [0, 0, 2, 0, 0, 0],
                    [-1, -1, 0, 4, 0, 0], [-1, 0, -1, 0, 4, 0], [0, -1, -1, 0, 0, 4]])

def features(nu):
    assert (1 - 3*nu*F(9, 20))*F(2, 5) < -F(13, 100)
    assert 6*u - 3*nu*F(9, 20)*F(2, 5) < F(5, 4)
    h = 2*nu*root**3
    s, H = l*(1-l)-h, 3*l*l-h
    for a, b, c in bits:
        z = s-F(13, 100)*(a-l)
        yield (a-l, u-a, b-a, a-b, c-a, a-c,
               z-(1-a)*b*c, z-a*(1-b)*c, z-a*b*(1-c),
               H+F(5, 4)*(a-l)-max(0, a+b+c-1))

def children(v):
    a, b, c = v
    ab, ac, bc = a+b, a+c, b+c
    return (np.stack([2*a, ab, ac]), np.stack([ab, 2*b, bc]),
            np.stack([ac, bc, 2*c]), np.stack([ab, bc, ac]))

fixes = {
    "33012103": [
        [2646813,0,1297654,0,1228316,0,1535800,1050218,1323529,1271780],
        [3314067,0,1390370,0,1551441,0,1621384,1888319,1257055,1523684],
        [2651695,0,1118490,0,1228316,0,1653605,1508826,1083005,1153975],
        [2847475,0,1561949,0,1341152,0,1447316,1055747,1935635,1604794],
        [3128127,0,1446753,0,1412591,0,1319754,1615257,1846497,1486390],
        [2955877,0,1316508,0,1247490,0,1655431,1513754,1788110,1209356],
        [2506764,0,1219782,0,1137633,0,1416138,937757,1239636,1197546],
        [2927831,0,1283201,0,1426777,0,1473256,1714186,1133860,1401184],
        [2528232,0,1141393,0,1187899,0,1542238,1269005,1121800,1159579],
    ],
    "33101230": [
        [2646813,0,1228316,0,1297654,0,1535800,1323529,1050218,1271780],
        [2847475,0,1341152,0,1561949,0,1447316,1935635,1055747,1604794],
        [2506764,0,1137633,0,1219782,0,1416138,1239636,937757,1197546],
        [3314067,0,1551441,0,1390370,0,1621384,1257055,1888319,1523684],
        [3128127,0,1412591,0,1446753,0,1319754,1846497,1615257,1486390],
        [2927831,0,1426777,0,1283201,0,1473256,1133860,1714186,1401184],
        [2651695,0,1228316,0,1118490,0,1653605,1083005,1508826,1153975],
        [2955877,0,1247490,0,1316508,0,1655431,1788110,1513754,1209356],
        [2528232,0,1187899,0,1141393,0,1542238,1121800,1269005,1159579],
    ],
    "3322321330": [
        [2850419,0,1325970,0,1315345,0,1444815,1622883,1384530,1383882],
        [2575198,0,982071,0,1062357,0,1026298,1433221,746809,1032795],
        [2957565,0,1438419,0,1403819,0,1565894,1496143,1519112,1498672],
        [2858505,0,1358411,0,1313098,0,1484548,1587599,1515054,1413977],
        [2851686,0,1245294,0,1315852,0,1338514,1689963,1059544,1317490],
        [2948660,0,1472118,0,1408366,0,1610516,1473437,1675359,1531077],
        [2779248,0,1264284,0,1309363,0,1511506,1614281,1344801,1378286],
        [2788135,0,1166095,0,1323174,0,1353230,1709901,875832,1312130],
        [2849822,0,1367397,0,1401044,0,1636689,1500104,1490605,1488790],
    ],
    "3322321331": [
        [100000000,0,0,0,0,0,0,0,0,0],
    ],
    "3322321332": [
        [3766566,0,1802415,0,1783309,0,1955392,1928230,1516619,1876163],
        [2502212,0,994884,0,1050302,0,1054533,1252390,829020,1043703],
        [2313626,0,1116828,0,1068954,0,1204060,916055,949157,1154062],
        [3796487,0,1891651,0,1854560,0,2062977,1983849,1588210,1972545],
        [2661386,0,1156468,0,1218506,0,1244506,1376414,953817,1223065],
        [2443774,0,1206735,0,1153945,0,1312523,1038531,1019444,1251102],
        [3681486,0,1750371,0,1854560,0,2084794,2038029,1193405,1918366],
        [2565921,0,1076682,0,1218506,0,1249714,1388206,702828,1211273],
        [2435296,0,1195552,0,1236400,0,1426747,1157462,820010,1305416],
    ],
    "3322321333": [
        [3169336,0,1061613,0,1143113,0,1085151,1584803,906532,1106256],
        [1935351,0,155818,0,166307,0,9913,187486,206846,167303],
        [3813403,0,1796679,0,1774812,0,1950389,1917623,1514349,1868643],
        [3625081,0,1547270,0,1643768,0,1663022,2134890,1274990,1638459],
        [2428985,0,523449,0,559089,0,478951,657167,482143,535556],
        [3858214,0,1911712,0,1874844,0,2088507,2006211,1604053,1993457],
        [3517705,0,1440213,0,1651793,0,1666105,2163517,934568,1625811],
        [3100417,0,1134150,0,1292552,0,1307884,1472987,731808,1284458],
        [3715754,0,1761941,0,1866819,0,2096192,2051444,1201237,1931103],
    ],
}

nu = F(99999, 100000)
f = tuple(features(nu))
den = lcm(*(F(x).denominator for row in f for x in row))
f = tuple(tuple(int(x*den) for x in row) for row in f)
leaves_checked = 0
weakest = None
for gate, (bank, leaves) in certificates.items():
    weights, tree = list(bank), dict(leaves)
    assert len(tree) == len(leaves)
    if gate == 11:
        del tree["332232133"]
        for path, new_weights in fixes.items():
            tree[path] = list(range(len(weights), len(weights)+len(new_weights)))
            weights.extend(new_weights)
    assert all(len(w) == 10 and all(type(x) is int and x >= 0 for x in w)
               for w in weights)
    word = np.array([
        [4*((gate >> (3*i+j)) & 1) + 2*b[j] + c[i]
         for b,c in product(bits, repeat=2)]
        for i,j in product(range(3), repeat=2)
    ])
    # Round each cell upward, so the rounded score is also nonnegative
    # on every target. Use Python integers until the overflow guard.
    values = [
        [-((-grid*sum(x*y for x,y in zip(w,row)))//(den*10**8)) for row in f]
        for w in weights
    ]
    abs_max = max(abs(x) for row in values for x in row)
    max_depth = max(map(len, tree))
    assert max_depth <= 16 and 16*36*(1 << max_depth)*abs_max < 2**63
    values = np.array(values, dtype=np.int64)

    stack = [("", E, E)]
    while stack:
        path, p, q = stack.pop()
        depth = len(path)
        if path not in tree:
            assert depth < max_depth
            next_cells = ([(p, nxt) for nxt in children(q)] if depth % 2
                          else [(nxt, q) for nxt in children(p)])
            stack.extend((path+str(d), a, b) for d,(a,b) in enumerate(next_cells))
            continue

        ids = tree.pop(path)
        assert len(ids) in (1,9) and all(0 <= i < len(weights) for i in ids)
        p2, q2 = nodes @ p, nodes @ q
        assert (p2 >= 0).all() and (q2 >= 0).all()
        assert (p2.sum(1) == p2[0].sum()).all() and (q2.sum(1) == q2[0].sum()).all()
        model_den = int(p2[0].sum()) * int(q2[0].sum())
        assert model_den == 4*(1 << depth)
        mass = (p2[:, None, :, None] * q2[None, :, None, :]).reshape(6, 6, 9)
        score = values[list(ids if len(ids) == 9 else ids*9)]
        score_nodal = np.stack([nodes @ score[:, w].reshape(3, 3) @ nodes.T
                                for w in range(8)], axis=2)
        poly_nodal = (score_nodal[:, :, word]*mass[:, :, :, None]).sum(axis=2)
        peak = int((convert @ poly_nodal.transpose(2,0,1) @ convert.T).max())
        assert peak < 0, (gate, path)
        osc = int((score.max(axis=1)-score.min(axis=1)).max())
        if osc:
            bound = F(-peak,16*model_den*osc)
            if weakest is None or bound < weakest[0]:
                weakest = bound, gate, path
        leaves_checked += 1
    assert not tree

assert leaves_checked == 2552 and weakest == (F(10573,27738793472),11,"33101230")
print(leaves_checked, leaves_checked*64*36, weakest)
