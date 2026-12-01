"""Exact upper-rounded score arithmetic on every product-simplex control."""
import ast
from fractions import Fraction as F
from itertools import combinations_with_replacement, product, permutations
from pathlib import Path
import sys
import numpy as np

SCALE=10**8
GRID=10**10
L=F(16641,56641); U=F(149,500)
h=F(25800,56641); q=h*h*(1-2*h); t=3*L*L-2*h**3
assert h*h==L*(1-L) and h>F(9,20) and 1-2*U>F(2,5)
assert F(-7,20)*F(2,5)<-F(13,100) and 6*U-3*F(9,20)*F(2,5)<F(5,4)
CELLS=list(product(range(2),repeat=3))
PAIRS=list(combinations_with_replacement(range(3),2))
ROW=[]
for a,b,c in CELLS:
    d=q-F(13,100)*(a-L)
    ROW.append([a-L,U-a,b-a,a-b,c-a,a-c,d-(1-a)*b*c,d-a*(1-b)*c,d-a*b*(1-c),
                t+F(5,4)*(a-L)-max(0,a+b+c-1)])


def read_literal(path):
    trees=ast.parse(path.read_text()).body
    return {s.targets[0].id:ast.literal_eval(s.value) for s in trees if isinstance(s,ast.Assign)}


def cover(code, data):
    bank,leaves=data
    from math import lcm
    den=lcm(*(F(x).denominator for row in ROW for x in row))
    numer=[[int(y*den) for y in row] for row in ROW]
    values=[]; oscillations=[]
    for w in bank:
        assert len(w)==10 and all(type(x)==int and x>=0 for x in w)
        raw=[sum(x*y for x,y in zip(w,row)) for row in numer]
        oscillations.append(F(max(raw)-min(raw),den*SCALE))
        values.append([-((-x*GRID)//(den*SCALE)) for x in raw])
    values=np.array(values,dtype=np.int64)
    mask=np.array([[(code>>(3*i+j)&1)*4+b[j]*2+c[i] for i,j in product(range(3),repeat=2)]
                   for b,c in product(CELLS,repeat=2)])
    bound=int(np.abs(values).max())
    assert max(oscillations)<=3
    tree=dict(leaves)
    assert len(tree)==len(leaves)
    maxdepth=max(map(len,tree))
    counts=[0,0]; margin=None
    def visit(path,left,right):
        nonlocal margin
        if path not in tree:
            assert len(path)<maxdepth
            v=left if len(path)%2==0 else right
            a,b,c=v
            ab,bc,ca=a+b,b+c,c+a
            children=((2*a,ab,ca),(ab,2*b,bc),(ca,bc,2*c),(ab,bc,ca))
            for i,child in enumerate(children):
                args=(np.array(child),right) if len(path)%2==0 else (left,np.array(child))
                visit(path+str(i),*args)
            return
        ids=tree.pop(path)
        assert len(ids) in (1,9) and all(type(k)==int and 0<=k<len(bank) for k in ids)
        mass=np.einsum('ai,bj->abij',left,right).reshape(9,9)
        denominator=1<<len(path)
        assert np.all(mass.sum(axis=1)==denominator) and np.all(mass>=0)
        # Each product contracts nonnegative integer masses. This guards every intermediate.
        if 4*denominator*bound>=2**63: mass=mass.astype(object)
        scores=(values[list(ids)][:,mask]@mass.T).transpose(2,0,1)
        if len(ids)==1:
            maximum=int(scores.max())
            counts[0]+=9*64
        else:
            score=scores.reshape(3,3,3,3,64)
            sums=(score+score.transpose(2,1,0,3,4)+score.transpose(0,3,2,1,4)+score.transpose(2,3,0,1,4))
            maximum=int(sums.max())
            denominator*=4
            counts[0]+=36*64
        assert maximum<0,(code,path,maximum)
        osc=max(oscillations[k] for k in ids)
        assert osc>0
        val=F(-maximum,denominator*GRID)/osc
        margin=val if margin is None else min(margin,val)
        counts[1]+=1
    unit=np.eye(3,dtype=np.int64)
    visit('',unit,unit)
    assert not tree and counts[1]==len(leaves)
    return counts,margin


def canonical(code):
    p=list(permutations(range(3)))
    return min(sum(((code>>(3*u[i]+v[j] if not flip else 3*u[j]+v[i]))&1)<<(3*i+j)
               for i,j in product(range(3),repeat=2)) for u,v,flip in product(p,p,range(2)))


if __name__=='__main__':
    codes=list(map(int,sys.argv[1:])) if len(sys.argv)>1 else sorted({canonical(c) for c in range(512)})
    archive=read_literal(Path(__file__).with_name("round19_certificates.py"))["COVER"]
    if len(sys.argv)==1: assert set(archive)==set(codes)
    count=0; patches=0; margin=F(1)
    for code in codes:
        (n,k),m=cover(code,archive[code])
        count+=n;patches+=k;margin=min(m,margin)
        print(code,n,k,float(m))
    print('classes, leaves, signs, min TV:',len(codes),patches,count,margin,float(margin))
