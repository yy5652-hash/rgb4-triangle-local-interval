"""Independent exact enumeration in Q[s,d]/(s^2-r(1-r),d^2-1+2r)."""
from fractions import Fraction as Q
from itertools import product


def check(r):
    square = (r*(1-r), 1-2*r)
    def const(value):
        return (Q(value), 0, 0, 0)
    def add(a, b):
        return tuple(x+y for x,y in zip(a,b))
    def scale(a, c):
        return tuple(c*x for x in a)
    def mul(a, b):
        out = [0]*4
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                if x and y:
                    factor = (square[0] if i&j&1 else 1)*(square[1] if i&j&2 else 1)
                    out[i^j] += x*y*factor
        return tuple(out)
    s = (0,1,0,0)
    parity_law = [(Q(1,2),0,Q(sign,2),0) for sign in (-1,1)]
    high = 2*r-Q(13,100)
    middle = (r/high-high)/2
    low = 1-high-middle
    pair = r*(2*r-Q(1,2))
    triple = add(const(3*pair-3*r*r), scale(s,2*square[0]))
    w = scale(triple,1/r)
    y = scale(add(const(pair),scale(triple,-1)),1/(high*middle))
    z = scale(add(const(pair), scale(w,-(1-low)**2)),1/low**2)
    x = scale(add(add(const(r),scale(z,-low)),
                  add(scale(y,high-1),scale(w,low-1))),1/low)
    t = add(const(1), add(scale(add(x,y),-2),scale(add(z,w),-1)))
    # Bits 0,1,2 of a mask select H,M,L. The two endpoints of source Z
    # read the left and right mask respectively.
    strategies = [(4,0,x),(0,4,x),(6,0,y),(0,6,y),(4,4,z),(3,3,w),(0,0,t)]
    binary = [(0,i,p) for i,p in enumerate(parity_law)]
    edge = binary+[(1,i,const(p)) for i,p in enumerate((high,middle,low))]
    opposite = binary+[(1,(a,b),p) for a,b,p in strategies]
    outputs = list(product(range(4),repeat=3))
    model = dict.fromkeys(outputs,const(0))
    def outcome(left, right, site):
        ld, l, _ = left
        rd, b, _ = right
        if ld != rd:
            return 0 if ld==0 else 3
        if ld==0:
            return 1+(l^b)
        if site==0:  # (Z,X)
            rare = (l[0] >> b)&1
        elif site==1:  # (X,Y)
            rare = l+b <= 1
        else:  # (Y,Z)
            rare = (b[1] >> l)&1
        return 2-int(rare)
    for z_i,x_i,y_i in product(opposite,edge,edge):
        key = (outcome(z_i,x_i,0),outcome(x_i,y_i,1),outcome(y_i,z_i,2))
        model[key] = add(model[key],scale(mul(mul(z_i[2],x_i[2]),y_i[2]),Q(1,8)))

    # Squared Born amplitude: sum over two independent computational histories;
    # a product of two local amplitudes requires only 1, r, 1-r or ±s.
    def overlap(o, a, b):
        if o in (0,3):
            return const(int(a == b == o))
        if a not in (1,2) or b not in (1,2):
            return const(0)
        if a != b:
            return s if o==1 else scale(s,-1)
        return const(1-r if o==a else r)
    histories = [tuple(2*bits[i-1]+1-bits[i] for i in range(3))
                 for bits in product(range(2),repeat=3)]
    for key in outputs:
        total = const(0)
        for a,b in product(histories,repeat=2):
            factors = [overlap(o,j,k) for o,j,k in zip(key,a,b)]
            total = add(total,mul(mul(factors[0],factors[1]),factors[2]))
        assert scale(total,Q(1,8)) == model[key], key
    assert sum(p[0] for p in model.values())==1
    assert all(sum(p[i] for p in model.values())==0 for i in (1,2,3))
    print(r, '64/64 exact; 225 source-label triples; nonzero outputs',
          sum(p!=const(0) for p in model.values()))


def check_majority_limit():
    r = Q(3,10)
    x_law = (Q(1,6), Q(1,3), Q(1,2))
    y_law = (Q(2,5), Q(3,5))
    z_law = ((0,2,Q(1,3)), (1,3,Q(1,10)), (4,0,Q(17,30)))
    anchor = ((1,1),(1,0),(0,0))
    marginals, majority = [Q(0)]*3, Q(0)
    for (i,p), (j,q), (u,v,z) in product(enumerate(x_law), enumerate(y_law), z_law):
        bits = ((u >> i)&1, (v >> j)&1, anchor[i][j])
        for k,bit in enumerate(bits):
            marginals[k] += bit*p*q*z
        majority += int(sum(bits)>=2)*p*q*z
    assert marginals == [r]*3 and majority == Q(19,300)
    assert 3*r/2-majority > 0 and (3*r/2-majority)**2 > 16*(r*(1-r))**3
    print('majority-only obstruction passes at r=3/10, with M=19/300')


if __name__ == '__main__':
    for point in (Q(14493,50000), Q(7,24), Q(47,160)):
        check(point)
    check_majority_limit()
