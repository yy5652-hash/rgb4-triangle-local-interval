"""Independently verify the continuous exclusion with Python integers only."""
import base64
import json
import zlib
from functools import cache
from itertools import product, permutations, combinations
from math import isqrt
from round13_scores import DATA

UNIT = 10**6
ERR = 100
bounds = ((130000,500000), (400000,UNIT), (0,180000), (293750,304000))
DEN = 2**32

def check_envelopes():
    for x in range(293750,304000,10):
        y=x+10
        h=x*(UNIT-x)
        root=isqrt(h)
        qtop=y*(UNIT-y)*(UNIT-2*root)
        ttop=3*y*y*UNIT-2*h*root
        # Compare the worst value of each affine envelope on this subinterval.
        assert 100*qtop <= (1850000-14*(y-293750))*UNIT**2
        assert 100*ttop <= (6990000+128*(x-293750))*UNIT**2
    # Negative covariance and low-state success < .18, uniformly after error.
    both=1850000 + 6990000 + 128*(304000-293750) + 200*ERR
    assert both*UNIT < 200*(293750-ERR)**2
    assert both*UNIT < 200*180000*(293750-ERR)
    assert 180000*UNIT+130000*(UNIT-180000)<(293750-ERR)*UNIT
    assert 180000*UNIT+500000*(400000-180000)<(293750-ERR)*UNIT
    # The direction-zero pair probability exceeds the square of its mean.
    assert (293750//2-18500)*UNIT > 304000**2

@cache
def coefficients(params):
    """Score columns in a common integer unit at a dyadic vertex."""
    w,p,t,r=params
    unit=UNIT*DEN
    tol=100*ERR*DEN
    cells=[]
    for b0,b1,c0,c1,a in product((0,1),repeat=5):
        moments=[0]*7
        for b,c,prob in ((b0,c0,w),(b1,c1,unit-w)):
            bits=a,b,c
            obs=list(bits)+[int(bits==word) for word in ((0,1,1),(1,1,0),(1,0,1))]
            obs.append(max(sum(bits)-1,0))
            for j,stat in enumerate(obs):
                moments[j]+=100*prob*stat
        terms=[]
        for j in range(3):
            dev=moments[j]-100*r
            delta=tol if j else 0
            terms.extend((dev-delta,-dev-delta))
        qcap=1850000*DEN-14*(r-293750*DEN)+tol
        kcap=6990000*DEN+128*(r-293750*DEN)+tol
        terms.extend(x-qcap for x in moments[3:6])
        terms.append(moments[6]-kcap)
        # Apply each conditional equality only inside the specified C type.
        for j in range(4):
            if j!=2*c0+c1:
                terms.extend([0]*6)
                continue
            d=(moments[1]-100*r,100*(unit*b0-p),100*(unit*(b0 & b1)-t))
            terms.extend((d[0]-tol,-d[0]-tol,d[1],-d[1],d[2],-d[2]))
        cells.append(terms)
    return cells

def main():
    check_envelopes()
    cuts,tree=json.loads(zlib.decompress(base64.b85decode(DATA)))
    it=iter(tree)
    pairs=list(combinations(range(5),2))
    counts=[0,0]
    used=set()
    least=None
    def walk(simplex):
        nonlocal least
        node=next(it)
        if node>=0:
            assert node<len(cuts) and node not in used
            used.add(node)
            vectors=cuts[node]
            assert len(vectors)==5 and all(len(v)==34 and all(type(s) is int and s>=0 for s in v) for v in vectors)
            weights=[[(j,x) for j,x in enumerate(v) if x] for v in vectors]
            mat=[coefficients(pt) for pt in simplex]
            for i in range(5):
                for j in range(i,5):
                    margin=min(sum(x*y[h] for h,x in weights[i])+sum(x*z[h] for h,x in weights[j])
                               for y,z in zip(mat[j],mat[i]))
                    assert margin>0,(node,i,j,margin)
                    least=margin if least is None else min(least,margin)
            counts[0]+=1
        elif node==-1:
            wl,bl,il,rl=map(min,zip(*simplex))
            wh,bh,ih,rh=map(max,zip(*simplex))
            unit=UNIT*DEN
            assert ((rl-ERR*DEN)*unit>180000*DEN*unit+wh*max(0,bh-180000*DEN)
                    or min(w*b+(unit-w)*il for w,b in product((wl,wh),(bl,bh)))>(rh+ERR*DEN)*unit)
            counts[1]+=1
        else:
            assert 0<=-node-2<len(pairs)
            i,j=pairs[-node-2]
            sums=tuple(x+y for x,y in zip(simplex[i],simplex[j]))
            assert all(z%2==0 for z in sums)
            mid=tuple(z//2 for z in sums)
            for k in (i,j):
                child=list(simplex)
                child[k]=mid
                walk(child)
    for axes in permutations(range(4)):
        pt=[l*DEN for l,h in bounds]
        simplex=[tuple(pt)]
        for k in axes:
            pt[k]=bounds[k][1]*DEN
            simplex.append(tuple(pt))
        walk(simplex)
    assert next(it,None) is None and len(used)==len(cuts)
    assert len(tree)==2*sum(counts)-24
    print(f'{counts[0]} certified simplexes, {counts[1]} elementary exclusions, '
          f'{480*counts[0]} positive Bernstein entries; minimum numerator {least}')
    print('1025 exact cap cells; covariance, parameter domain and direction-zero bounds passed')

if __name__=='__main__':
    main()
