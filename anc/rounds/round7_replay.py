"""Independent labeled-graph reconstruction and power-to-Bernstein replay."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, lcm

def add(a,b):
    return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]

def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c

def power(a,k):
    out=[1]
    for _ in range(k):
        out=mul(out,a)
    return out

def scale(a,k):
    return [k*x for x in a]

def control_functions(left,right):
    t=[left,right-left]
    d=add([1],power(t,2))
    prob=[power(add(power(t,j),scale(power(t,3-j),(-1)**j)),2) for j in range(4)]
    pol=[power(d,6),mul(power(t,2),power(d,5)),mul(power(t,4),power(d,4)),
         add(scale(mul(power(t,4),power(d,4)),3),scale(mul(power(t,3),power(d,3)),-2))]
    pol += [mul(q,power(d,3)) for q in prob]
    pol += [mul(x,y) for x in prob for y in prob]
    return [[sum(p[j]*F(comb(k,j),comb(12,j)) for j in range(min(k+1,len(p)))) for p in pol]
            for k in range(13)]

edges=[(a,b) for a,b in combinations(range(6),2) if a//2!=b//2]
def bit(a,b):
    return 1<<edges.index(tuple(sorted((a,b))))
def code(g,seq):
    return sum((1<<i) for i,e in enumerate(seq) if g&e)
def relabels():
    moves=[]
    for p in permutations((0,1,2)):
        for flips in product((0,1),repeat=3):
            v=[2*p[i//2]+(i%2^flips[i//2]) for i in range(6)]
            moves.append([bit(v[a],v[b]) for a,b in edges])
    seen=set()
    orbits=[]
    for g in range(4096):
        if g not in seen:
            orb={sum(v for k,v in enumerate(rule) if g&(1<<k)) for rule in moves}
            orbits.append(sorted(orb))
            seen.update(orb)
    assert len(orbits)==144 and len(seen)==4096
    return orbits

def disconnected_test(rep):
    e=[(a,b) for i,(a,b) in enumerate(edges) if rep>>i&1]
    for a,b in e:
        if len(e)>1 and sum(x in (a,b) or y in (a,b) for x,y in e)==1:
            # Primary verifier picks any isolated edge. Several such options
            # give identical symmetrized rows; choose the first in sorted order.
            return rep,rep^bit(a,b)

def fixed_bases():
    masks=[]
    for pat in range(16):
        variants=[]
        for transpose,sy,sz in product((0,1),repeat=3):
            val=0
            for a,b in product((0,1),repeat=2):
                i,j=(b,a) if transpose else (a,b)
                val|=((pat>>(2*a+b))&1)<<(2*(i^sy)+(j^sz))
            variants.append(val)
        if pat==min(variants):
            masks.append(pat)
    assert len(masks)==6
    return masks

def outer(vectors,n):
    assert all(len(v)==n for v in vectors)
    return [[sum(v[i]*v[j] for v in vectors) for j in range(n)] for i in range(n)]

def coefficients(witness,orbits):
    # Per graph, accumulate coefficients of 1, r, r^2, T, Q_j and Q_i Q_j.
    scale=10**12
    lambdas,eta,sectors=witness
    assert len(lambdas)==38 and len(eta)==64 and min(eta)>=0
    masks=[z for orb in orbits if (z:=disconnected_test(orb[0]))]
    base_codes=fixed_bases()
    base=[bit(y,z) for y in (2,3) for z in (4,5)]
    wings=[[bit(x,v) for v in range(2,6)] for x in (0,1)]
    half=[[bit(x,x+2),bit(x,4),bit(x,5),bit(x+2,4),bit(x+2,5)] for x in (0,1)]
    tris=[[bit(x,x+2),bit(x+2,x+4),bit(x,x+4)] for x in (0,1)]
    pair=bit(0,2)|bit(0,4)
    triangle=pair|bit(2,4)
    result=[]
    for s,(direct,blocks) in enumerate(sectors):
        grams=[outer(v,n) for v,n in zip(blocks,[16]*6+[31,9],strict=True)]
        assert len(direct)==2+len(masks)
        linear=[k*scale for k in lambdas]
        cross=[k*scale for k in eta]
        partial=[k*scale for k in direct]
        # Joint-cell coefficients grouped by triangle labels.
        cell={}
        for i,j in product(range(8),repeat=2):
            f=[0]*24
            for a in range(8):
                for b in range(a+1):
                    z=linear[2+a*(a+1)//2+b]
                    if s:
                        f[0]+=z*((i,j)==(7-a,7-b))
                    else:
                        f[0]-=z*((i,j)==(a,b))
                        f[8+4*a.bit_count()+b.bit_count()]-=z
                        if i==b:
                            f[4+a.bit_count()]+=z
                        if i==a:
                            f[4+b.bit_count()]+=z
            if not s:
                f[0]-=cross[8*i+j]
                for a in range(8):
                    f[4+a.bit_count()]+=cross[8*a+i]
                f[2]-=2*linear[0]
                f[3]-=linear[1]
            f[1]-=partial[1]
            cell[i,j]=f
        for orb in orbits:
            total=[0]*24
            for g in orb:
                i,j=[code(g,e) for e in tris]
                a,b=[code(g,e) for e in half]
                v=cell[i,j].copy()
                v[0]+=partial[1]*bool(g&bit(0,2))
                for coef,(h,rest) in zip(partial[2:],masks):
                    v[0]+=coef*(g&h==h)
                    v[1]-=coef*(g&rest==rest)
                v[0]+=linear[0]*(g&pair==pair)
                v[0]+=linear[1]*((3*(g&pair==pair)-(g&triangle==triangle)) if s else (g&triangle==triangle))
                pat=code(g,base)
                if pat in base_codes:
                    ix,jx=[code(g,e) for e in wings]
                    v[0]+=grams[base_codes.index(pat)][ix][jx]
                if a and b:
                    v[0]+=grams[-2][a-1][b-1]
                cov=grams[-1]
                v[0]+=cov[0][0]+2*cov[0][1+i]+cov[1+i][1+j]
                total=[x+y for x,y in zip(total,v)]
            result.append((total,len(orb)))
    return result

def bounds(left,right,ca,cb):
    controls=control_functions(left,right)
    dens=[lcm(*(v.denominator for v in row)) for row in controls]
    ints=[[int(v*den) for v in row] for row,den in zip(controls,dens)]
    for k in range(14):
        vals=[]
        for (a,n),(b,m) in zip(ca,cb,strict=True):
            assert n==m
            val=F(0)
            if k<13:
                val+=F((13-k)*sum(i*j for i,j in zip(a,ints[k])),dens[k])
            if k:
                val+=F(k*sum(i*j for i,j in zip(b,ints[k-1])),dens[k-1])
            vals.append(val/(13*n*10**24))
        yield max(vals[:144])+max(vals[144:])

if __name__=='__main__':
    from round7_weights import KNOTS,WEIGHTS
    orbits=relabels()
    co=[coefficients(w,orbits) for w in WEIGHTS]
    worst=max(z for i in range(len(co)-1)
              for z in bounds(F(KNOTS[i],100000),F(KNOTS[i+1],100000),co[i],co[i+1]))
    assert worst<0
    print('Independent power-basis replay, worst scaled upper bound',float(worst))
