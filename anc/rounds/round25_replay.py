"""Independent rational replay: hidden histories, unsymmetrized path LP and roots."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt, prod


histories = tuple(product((0, 1), repeat=3))
outcomes = tuple(product(range(4), repeat=3))  # 0, 1_plus, 1_minus, 2
pairs = tuple(product((0, 1), repeat=2))
r0 = Q(16641, 56641)


def buffer():
    return {flags: dict.fromkeys(outcomes, Q(0)) for flags in histories}


def probabilities(l, r, mean):
    if l != r:
        return [(0 if l < r else 3, Q(1))]
    return [(1, (1+mean)/2), (2, (1-mean)/2)]


def deposit(block, choices, scale):
    for sample in product(*choices):
        key = tuple(i for i,_ in sample)
        block[key] += scale*prod(p for _,p in sample)


def model(retain):
    """Each edge sends signed views to its two ends; cuts make the views independent."""
    table = buffer()
    x = 1-2*r0
    for flags, block in table.items():
        for left in product((-1,1), repeat=3):
            for right in product((-1,1), repeat=3):
                weight = prod((t*int(a == b)+(1-t)/2)/2
                              for a,b,t in zip(left,right,retain))
                if not weight:
                    continue
                choices = []
                for i in range(3):
                    j = (i-1)%3
                    d = 1-2*flags[i]
                    m = d*x+Q(right[j]+d*left[i],8)+Q(i+1,24)*right[j]*left[i]
                    assert abs(m) <= 1
                    choices.append(probabilities(flags[j],flags[i],m))
                deposit(block, choices, weight)
    return table


def spin(i):
    return 3-2*i  # maps the two fine codes 1,2 to +1,-1


def moment(block, indices):
    return sum(p*prod(spin(key[i]) for i in indices) for key,p in block.items() if p)


def strength(table):
    return sum(moment(table[(d,)*3],range(3)) for d in (0,1))/2


def verify_full(table, biases, K):
    """Diagonal token histories plus the signed, unconditioned interference cell."""
    actual = {key:sum(row[key] for row in table.values())/8 for key in outcomes}
    predicted = dict.fromkeys(outcomes, Q(0))
    for f in histories:
        choices = [probabilities(f[i-1],f[i], (1-2*f[i])*biases[i]) for i in range(3)]
        deposit(predicted, choices, Q(1,8))
    for key in product((1,2),repeat=3):
        predicted[key] += K*prod(map(spin,key))/32
    assert sum(actual.values()) == 1 and actual == predicted


def direct_wiring():
    ts = (Q(5,7),Q(4,5),Q(3,4))
    table = model(ts)
    bias = [1-2*r0]*3
    initial = strength(table)
    verify_full(table, bias, initial)
    mixture = Q(0)
    for kept in histories:
        vertex = model(tuple(map(Q,kept)))
        k = strength(vertex)
        verify_full(vertex,bias,k)
        mixture += k*prod(t if b else 1-t for b,t in zip(kept,ts))
    assert initial == mixture

    a = Q(999,1000)
    for i in (1,2,0):
        j, h = (i+1)%3, (i+2)%3
        neg = table[(1,1,1)]
        agree = sum(p for key,p in neg.items() if key[i] == key[j])
        conditional = sum(p*spin(key[h]) for key,p in neg.items() if key[i] == key[j])/agree
        p_old = bias[i]*bias[j]
        lost_pair = p_old*(1-a*a)
        reset = lost_pair/agree
        assert 0 <= reset <= 1-a
        new = buffer()
        for flags, block in table.items():
            beta = reset if flags[i] else Q(0)
            weights = ((1-beta+a)/2,(1-beta-a)/2,beta/2,beta/2)
            for key,v in block.items():
                if not v:
                    continue
                for branch,weight in enumerate(weights):
                    out = list(key)
                    for endpoint, other in ((i,False),(j,True)):
                        if key[endpoint] in (1,2):
                            if branch == 1:
                                out[endpoint] = 3-key[endpoint]
                            elif branch >= 2:
                                out[endpoint] = 1+int((branch == 3) != other)
                    new[flags][tuple(out)] += v*weight
        assert strength(table)-strength(new) == lost_pair*conditional
        table = new
        bias[i] *= a
        bias[j] *= a
        verify_full(table,bias,strength(table))
    print('12 full 64-cell laws; eight cut vertices; all three conditional resets exact')


def inverse(matrix):
    size = len(matrix)
    aug = [list(map(Q,row))+[Q(i == j) for j in range(size)]
           for i,row in enumerate(matrix)]
    for k in range(size):
        pivot = next((i for i in range(k,size) if aug[i][k]),None)
        if pivot is None:
            return None
        aug[k],aug[pivot] = aug[pivot],aug[k]
        aug[k] = [a/aug[k][k] for a in aug[k]]
        for i in range(size):
            if i != k:
                c = aug[i][k]
                aug[i] = [a-c*b for a,b in zip(aug[i],aug[k])]
    return [row[size:] for row in aug]


def path_witness(r):
    table = buffer()
    z = min(2*r*r,r/2)
    for flags,block in table.items():
        for a,c in pairs:
            m = r**(a+c)*(1-r)**(2-a-c)
            middle = ((r-2*z,z,z,Q(0)) if flags[1] == 0
                      else (r-2*r*r+z,Q(0),Q(0),2*r*r-z))
            b = middle[2*a+c]/m
            # Source AB carries a; BC carries c. AC has only its fair token flag.
            rare = (Q(a),b,Q(c))
            choices = [probabilities(flags[i-1],flags[i],(1-2*flags[i])*(1-2*rare[i]))
                       for i in range(3)]
            deposit(block,choices,m)
    verify_full(table,[1-2*r]*3,min(8*r*r,2*r))


def path_vertices():
    # Variables are joint masses of middle rare AND each ordered endpoint pattern.
    columns = [(int(d==0),int(d==1),a,c) for d in (0,1) for a,c in pairs]
    bases = []
    for free in combinations(range(8),4):
        inv = inverse(list(zip(*(columns[i] for i in free))))
        if inv is not None:
            bases.append((free, sorted(set(range(8))-set(free)), inv))
    vertices = 0
    for r in (Q(1,10),Q(6,25),Q(1,4),r0,Q(9,25),Q(1,2)):
        caps = [r**(a+c)*(1-r)**(2-a-c) for a,c in pairs]*2
        best = Q(-2)
        for free,fixed,inv in bases:
            for at_cap in product((0,1), repeat=4):
                b = [r,r,2*r*r,2*r*r]
                mass = [Q(0)]*8
                for k,bit in zip(fixed,at_cap):
                    mass[k] = bit*caps[k]
                    b = [n-mass[k]*v for n,v in zip(b,columns[k])]
                for k,row in zip(free,inv):
                    mass[k] = sum(a*v for a,v in zip(row,b))
                if any(not (0 <= q <= u) for q,u in zip(mass,caps)):
                    continue
                vertices += 1
                # Sum physical triples directly for B=0 and B=1 in both sectors.
                K = sum((1 if i<4 else -1)*(-1)**sum(pairs[i%4])*(u-2*q)
                        for i,(q,u) in enumerate(zip(mass,caps)))/2
                best = max(best,K)
        assert best == min(8*r*r,2*r)
        path_witness(r)
    print('unsymmetrized path LP:', vertices, 'feasible basis vertices; six 64-cell maximizers')


def radical_check():
    old = Q(1031144795209,3472551045209)
    goal = 1-2*old
    coefficient = 1/goal-2
    scale = 10**90

    def roots(q):
        m = isqrt(q.numerator*scale**2//q.denominator)
        return Q(m,scale),Q(m+1,scale)

    s,t = roots(1-goal**2)
    v = 1-Q(1,200000000)
    lo = Q('0.2969415792117577360952876029059938491356893619223279110')
    hi = lo+Q(1,10**55)
    for r, sign in ((lo,-1),(hi,1)):
        x = 1-2*r
        a,b = roots(1-x*x)
        cost = 3*(x*x-goal*x)*coefficient
        assert b**3-cost < v*s**3 if sign < 0 else a**3-cost > v*t**3
    x = 1-2*r0
    cost = 3*coefficient*x*(x-goal)
    k_lo,k_hi = roots(1-x*x)
    cap_lo,cap_hi = v*s**3+cost,v*t**3+cost
    path, single = 2*r0,4*x*r0*r0
    assert (k_lo**3-path)/(cap_hi-path) > Q('0.94059195457450861192508852664737301717992494946209')
    t0 = Q('0.9807408325098924294025072869441139694307866842691762264')
    for t,cap,sgn in ((t0,cap_hi,-1),(t0+Q(1,10**55),cap_lo,1)):
        moment_cap = sum(t**n*(1-t)**(3-n)*k for n,k in enumerate((0,3*single,3*path,cap)))
        assert moment_cap < k_lo**3 if sgn == -1 else moment_cap > k_hi**3
    print('independent integer-root intervals passed for the endpoint and both retention tests')


if __name__ == '__main__':
    radical_check()
    direct_wiring()
    path_vertices()
