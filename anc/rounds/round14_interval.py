"""Exact integer verification of the reflected-web upper score on a z interval."""
from fractions import Fraction as F
from functools import cache
from math import comb, lcm
from round14_web import EDGES, PARTS, counts, classes, bit_indices, project, row_counts

@cache
def orbits():
    return classes(EDGES,PARTS,((0,1,2),(1,0,2)))[0]

@cache
def patterns(kind):
    kinds=((2,),(0,),(0,1),(0,2),(0,1,2))[kind]
    a={PARTS[i][0] for i in kinds}
    b={PARTS[i][1] for i in kinds}
    fixed=set(sum(PARTS,()))-a-b
    base=[e for e in EDGES if set(e)<=fixed]
    wing=[e for e in EDGES if set(e)<=fixed|a and set(e)&a]
    swap={PARTS[i][0]:PARTS[i][1] for i in kinds}
    twin=[tuple(swap.get(x,x) for x in edge) for edge in wing]
    lists=[bit_indices(es,EDGES) for es in (base,wing,twin)]
    return [[tuple(project(g,idx) for idx in lists) for g in orbit] for orbit in orbits()]

@cache
def square(kind,base,v):
    return [sum(v[i]*v[j] for pat,i,j in e if pat==base) for e in patterns(kind)]

@cache
def basic():
    return [row_counts(entry) for entry in counts()[1]]

def coefficients(witness):
    eq,cap,psd=witness
    eq,cap=dict(eq),dict(cap)
    assert all(k[0] in ('mean','sym') for k in eq)
    assert all(k[0] in ('cap','budget') and n>=0 for k,n in cap.items())
    out=[]
    # A column is the sum, over its orbit, of A+B*r+C*q+D*T.
    for row in basic():
        v=[0]*4
        for key,(a,b) in row.items():
            group=key[0]
            if key in eq:
                v[0]+=eq[key]*a
                v[1]+=eq[key]*b
            if key in cap:
                v[0]+=cap[key]*a
                v[2 if group=='cap' else 3]+=cap[key]*b
        out.append([i*10**6 for i in v])
    for (kind,base,vec),n in psd:
        assert type(n) is int and n>=0
        for col,x in zip(out,square(kind,base,tuple(vec)),strict=True):
            col[0]+=n*x
    return out

def basis(left,right):
    # Coefficients of D^3, z^2 D^2, z^2(1-z)^2 and 3z^4 D - 2z^3, D=1+z^2.
    polys=((1,0,3,0,3,0,1),(0,0,1,0,2,0,1),(0,0,1,-2,1),(0,0,0,-2,3,0,3))
    def controls(p,k):
        return sum(c*comb(i,j)*left**(i-j)*(right-left)**j*F(comb(k,j),comb(6,j))
                   for i,c in enumerate(p) for j in range(min(k,i)+1))
    mat=[[controls(p,k) for p in polys] for k in range(7)]
    den=lcm(*(x.denominator for row in mat for x in row))
    return [[int(x*den) for x in row] for row in mat],den

def worst(left,right,ca,cb):
    mat,den=basis(left,right)
    def control(k,a,b):
        x=(7-k)*sum(i*j for i,j in zip(mat[k],a)) if k<7 else 0
        y=k*sum(i*j for i,j in zip(mat[k-1],b)) if k else 0
        return x+y
    return max(control(k,a,b) for a,b in zip(ca,cb,strict=True) for k in range(8)),den*7

if __name__=='__main__':
    from round14_certificate import KNOTS, WITNESSES
    z=list(map(F,KNOTS))
    assert len(z)==len(WITNESSES) and all(a<b for a,b in zip(z,z[1:]))
    coeff=list(map(coefficients,WITNESSES))
    for a,b,A,B in zip(z,z[1:],coeff,coeff[1:]):
        score,den=worst(a,b,A,B)
        assert score<0
        print(a,b,'max integer control',score,'denominator',den)
    print((len(z)-1)*8*1897,'strictly negative integer controls')
