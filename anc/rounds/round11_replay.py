"""Independent Decimal replay for the asymmetric RGB4 boundary. Standard library only."""
from decimal import Decimal as D, getcontext
from itertools import combinations, product

getcontext().prec = 110
ZERO, ONE = D(0), D(1)
TOL = D("1e-90")
EDGES = ((0, 1), (0, 2), (1, 2))
BITS = tuple(product(range(2), repeat=3))


def solve(matrix, rhs):
    """Gauss-Jordan solve with row pivoting."""
    rows = [list(a) + [b] for a, b in zip(matrix, rhs)]
    for j in range(len(rows)):
        p = max(range(j, len(rows)), key=lambda k: abs(rows[k][j]))
        assert abs(rows[p][j]) > D("1e-65")
        rows[j], rows[p] = rows[p], rows[j]
        div = rows[j][j]
        rows[j] = [v / div for v in rows[j]]
        for i, row in enumerate(rows):
            if i != j:
                rows[i] = [x - row[j] * y for x, y in zip(row, rows[j])]
    return [row[-1] for row in rows]


def newton(fun, guess):
    point = list(map(D, guess))
    step = D("1e-30")
    for _ in range(12):
        y = fun(*point)
        if max(map(abs, y)) < D("1e-104"):
            return point
        cols = []
        for i in range(len(point)):
            left, right = point[:], point[:]
            left[i] -= step
            right[i] += step
            cols.append([(b-a)/(2*step) for a,b in zip(fun(*left), fun(*right))])
        dx = solve(zip(*cols), y)
        point = [x-u for x,u in zip(point, dx)]
    raise AssertionError("root iteration")


def budgets(r):
    h = r*(1-r)
    return h*(1-2*h.sqrt()), 3*r*r-2*h*h.sqrt()


def parameters(r, a, endpoint=False):
    q, T = budgets(r)
    b = (r-a*a)/(2*a)
    c = 1-a-b
    w = (T-3*q)/(2*r)
    st = q/(a*b)
    if endpoint:
        z = (q - b*b*w)/(c*c)
        s = (1-w-z)/2
        t = st/s
    else:
        s, z, t = st, 1-w-2*st, ONE
    return b,c,w,s,z,t


def residual(r, a, endpoint=False):
    b,c,w,s,z,t = parameters(r,a,endpoint)
    q, _ = budgets(r)
    return [s*t*(1-a) + z*c + w*(1-c) - r, z*c*c+w*b*b-q]


def root_eq(x, a):
    return residual(x*x/(1+x*x), a)


def source_masses(params):
    a,b,A,B,s,S,z = params
    return ((a,b,1-a-b),(A,B,1-A-B),(s,S,z,1-s-S-z))


def tables(t):
    return (
        ((1,1,0),(1,0,0),(0,0,0)),
        ((0,0,0,1),(t,0,0,1),(t,0,1,0)),
        ((0,0,0,1),(0,t,0,1),(0,t,1,0)),
    )


def rare_law(params, tab):
    masses = source_masses(params)
    law = {e: ZERO for e in BITS}
    for marks in product(*(range(len(m)) for m in masses)):
        x,y,z = marks
        weight = masses[0][x]*masses[1][y]*masses[2][z]
        prob = [tab[i][marks[j]][marks[k]] for i,(j,k) in enumerate(EDGES)]
        for e in BITS:
            mass = weight
            for bit,p in zip(e,prob):
                mass *= p if bit else 1-p
            law[e] += mass
    return law


def moment(e):
    n = sum(e)
    return (*e, *(int(n == 2 and not b) for b in e), max(0,n-1))


def moments(law):
    return [sum(mass*moment(e)[j] for e,mass in law.items()) for j in range(7)]


def four_output(r, params, t):
    """Enumerate all Cartesian hidden variables; separately sum Born amplitudes."""
    tab = tables(t)
    masses = source_masses(params)
    p = (1-(1-2*r).sqrt())/2
    # Zero and one denote zero/two tokens; symbols 2+i denote chi_i.
    outcomes = tuple(product(range(4),repeat=3))
    model = dict.fromkeys(outcomes,ZERO)
    option = [tuple((0,k,v/2) for k,v in enumerate((1-p,p))) +
              tuple((1,k,v/2) for k,v in enumerate(row)) for row in masses]
    # The ordered local qubits are (incoming flag, 1-outgoing flag).
    # A cycle through source labels X,Y,Z gives (X,Y), (Z,X), (Y,Z).
    ordered = ((0,1),(2,0),(1,2))
    for draw in product(*option):
        flags, marks, weights = zip(*draw)
        outputs = []
        for i,((prior,after),(j,k)) in enumerate(zip(ordered,EDGES)):
            left, right = flags[prior], 1-flags[after]
            if left == right:
                outputs.append(((left,ONE),))
            else:
                if left == 0:
                    chi0 = 1-(marks[j]^marks[k])
                else:
                    chi0 = tab[i][marks[j]][marks[k]]
                outputs.append(((2,chi0),(3,1-chi0)))
        for event in product(*outputs):
            out, v = zip(*event)
            model[out] += weights[0]*weights[1]*weights[2]*v[0]*v[1]*v[2]
    u, v = (1-r).sqrt(), r.sqrt()
    amp = dict.fromkeys(outcomes,ZERO)
    for flags in BITS:
        factors = []
        for j,k in ordered:
            qubits = flags[j],1-flags[k]
            if qubits in ((0,0),(1,1)):
                factors.append(((qubits[0],ONE),))
            elif qubits == (0,1):
                factors.append(((2,u),(3,v)))
            else:
                factors.append(((2,v),(3,-u)))
        for term in product(*factors):
            out, vals = zip(*term)
            amp[out] += vals[0]*vals[1]*vals[2]
    assert abs(sum(model.values())-1) < TOL
    largest = max(abs(model[o]-amp[o]*amp[o]/8) for o in outcomes)
    assert largest < TOL
    return largest


def dual_check(params, r):
    tab = tables(ONE)
    base = moments(rare_law(params,tab))
    cols = []
    for j in range(7):
        y = list(params)
        y[j] += 1
        cols.append([v-b for v,b in zip(moments(rare_law(y,tab)),base)])
    # X_H, X_M, Z_A, Z_L against the last mark in each part.
    sample = [cols[j] for j in (0,1,4,6)]
    A = [[u[3],u[4]+u[5],-u[0],-u[1]-u[2]] for u in sample]
    l0,l,alpha,beta = solve(A,[-u[6] for u in sample])
    coeff = (-alpha,-beta,-beta,l0,l,l,ONE)
    assert min(l0,l) > 0
    dot = lambda a,b: sum(x*y for x,y in zip(a,b))
    assert max(abs(dot(coeff,u)) for u in cols) < TOL
    fstar = dot(coeff,base)
    scores = {e:dot(coeff,moment(e)) for e in BITS}
    masses = source_masses(params)
    gaps = []
    for i in range(3):
        j,k = (h for h in range(3) if h != i)
        incident = [n for n,edge in enumerate(EDGES) if i in edge]
        neighbors = [next(h for h in EDGES[n] if h != i) for n in incident]
        slots = [(n,v) for n,h in zip(incident,neighbors) for v in range(len(masses[h]))]
        old = set()
        for mark in range(len(masses[i])):
            typ = []
            for n,v in slots:
                a,b = (mark,v) if EDGES[n][0] == i else (v,mark)
                typ.append(tab[n][a][b])
            old.add(tuple(typ))
        gaps_i = []
        for typ in product(range(2),repeat=len(slots)):
            row = dict(zip(slots,typ))
            f = ZERO
            marks = [0,0,0]
            for a,b in product(range(len(masses[j])),range(len(masses[k]))):
                marks[j], marks[k] = a,b
                event = []
                for n,(h,g) in enumerate(EDGES):
                    if i in (h,g):
                        other = g if h == i else h
                        event.append(row[n,marks[other]])
                    else:
                        event.append(tab[n][marks[h]][marks[g]])
                f += masses[j][a]*masses[k][b]*scores[tuple(event)]
            if typ in old:
                assert abs(f-fstar) < TOL
            else:
                gaps_i.append(f-fstar)
        assert min(gaps_i) > 0
        gaps.append((2**len(slots),len(old),min(gaps_i)))
    # Flip each single edge-response entry. Its conditional score includes
    # the input-pair probability, hence this is the response-parameter derivative.
    flip = []
    for n,edge in enumerate(tab):
        for a,row in enumerate(edge):
            for b,bit in enumerate(row):
                altered = [[list(v) for v in table] for table in tab]
                altered[n][a][b] = 1-bit
                flip.append(dot(coeff,moments(rare_law(params,altered)))-fstar)
    assert len(flip) == 33 and min(flip) > 0
    h = r*(1-r)
    qp = (1-2*r)*(1-3*h.sqrt())
    Tp = 6*r - 3*(1-2*r)*h.sqrt()
    target_derivative = -alpha-2*beta+(l0+2*l)*qp+Tp
    assert target_derivative < 0
    # Seven constraint derivatives; coordinate eight is (X_H-Y_H)/2.
    vcol = [-ONE]*3+[-qp]*3+[-Tp]
    jac = [list(row) for row in zip(*cols,vcol)]
    jac.append([D(".5"),ZERO,D("-.5"),ZERO,ZERO,ZERO,ZERO,ZERO])
    tangent = solve(jac,[ZERO]*7+[ONE])
    assert abs(tangent[-1]) < TOL
    def along(sign):
        y = [v + sign*dv for v,dv in zip(params,tangent)]
        return moments(rare_law(y,tab))
    # Weights enter cubically, so the two-sided unit difference is exactly
    # the directional second derivative of the seven sector moments.
    lhs = [a+b-2*c for a,b,c in zip(along(1),along(-1),base)]
    curvature = solve(jac,[-x for x in lhs] + [ZERO])[-1]
    assert curvature < 0 and abs(curvature-dot(coeff,lhs)/target_derivative) < TOL
    return coeff, fstar,min(scores.values()),gaps,min(flip),target_derivative,curvature


def main():
    x,a = newton(root_eq,[".64493974881250",".45858736284690"])
    r = x*x/(1+x*x)
    b,c,w,s,z,t = parameters(r,a)
    params = [a,b,a,b,s,s,z]
    assert all(v>0 for m in source_masses(params) for v in m)
    q,T = budgets(r)
    assert max(abs(v-b0) for v,b0 in zip(moments(rare_law(params,tables(t))),
                                            [r]*3+[q]*3+[T])) < TOL
    print("root x,a,r:",x,a,r)
    print("max of 64 Born differences at root:", four_output(r,params,t))
    coeff,star,fmin,gaps,flip,slope,curvature = dual_check(params,r)
    print("dual in (m0,m1,m2,d0,d1,d2,K) order:",*[f"{v:.16g}" for v in coeff])
    print("F*, Fmin:",f"{star:.18g}",f"{fmin:.18g}")
    print("unilateral (#all,#old,min new gap):",[(n,k,f"{v:.16g}") for n,k,v in gaps])
    print("min cell-flip derivative, target slope, r_hh:",
          *(f"{v:.24g}" for v in (flip,slope,curvature)))
    r0 = D(29375901)/100000000
    a0, = newton(lambda a: residual(r0,a,True)[:1],[str(a)])
    b,c,w,s,z,t = parameters(r0,a0,True)
    params0 = [a0,b,a0,b,s,s,z]
    assert 0<t<1 and all(v>0 for m in source_masses(params0) for v in m)
    print("old endpoint t, max of 64 Born differences:",t,four_output(r0,params0,t))


if __name__ == "__main__":
    main()
