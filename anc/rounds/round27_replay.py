"""Independent polynomial sign certificate and a 64-hidden-triple construction replay."""
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt, prod


def bernstein(values):
    """Exact controls on [0,1] from values at j/n, assuming degree <= n."""
    n = len(values)-1
    power = [F(0)]*(n+1)
    basis = [F(1)]
    for j in range(n+1):
        for k,c in enumerate(basis):
            power[k] += values[0]*c
        values = [b-a for a,b in zip(values,values[1:])]
        # Next basis binom(n*x,j+1) from binom(n*x,j).
        basis = [(n*a-j*b)/(j+1) for a,b in zip([0]+basis,basis+[0])]
    return [sum(power[k]*comb(i,k)/comb(n,k) for k in range(i+1)) for i in range(n+1)]


def certify_polynomial():
    k0,k1 = F(6449,10000),F(32577,50000)
    assert k0*k0 < F(47,113) and k1*k1 > F(149,351)
    def polynomial(k, v):
        R = k*k
        D = 1+R
        l = R*D+2*v*k
        return (l*l-R*D**3)**3-(l**3-2*R*l*D**3+2*R**2*D**4)**2
    # The displayed expression has bidegree at most (24,6).
    columns = [bernstein([polynomial(k0+(k1-k0)*i/24, F(999,1000)+F(j,6000))
                          for j in range(7)]) for i in range(25)]
    controls = [c for row in zip(*columns) for c in bernstein(list(row))]
    assert len(controls)==175 and min(controls)>0
    print('PASS: 175 positive rational bivariate Bernstein coefficients')


SCALE = 10**95


class I:
    """Outward integer endpoints, units of 1/SCALE."""
    def __init__(self, lo, hi):
        self.lo,self.hi = lo,hi

    @classmethod
    def make(cls,value):
        if isinstance(value, cls):
            return value
        x=F(value)*SCALE
        return cls(x.numerator//x.denominator, -(-x.numerator//x.denominator))

    def __add__(self,other):
        y=I.make(other)
        return I(self.lo+y.lo,self.hi+y.hi)

    __radd__=__add__

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __sub__(self,other):
        return self+(-I.make(other))

    def __rsub__(self,other):
        return I.make(other)+(-self)

    def __mul__(self,other):
        y=I.make(other)
        a=[u*v for u in (self.lo,self.hi) for v in (y.lo,y.hi)]
        return I(min(a)//SCALE,-(-max(a)//SCALE))

    __rmul__=__mul__

    def __truediv__(self,other):
        y=I.make(other)
        assert y.lo>0
        return self*I(SCALE**2//y.hi,-(-SCALE**2//y.lo))

    def sqrt(self):
        assert self.lo>=0
        return I(isqrt(self.lo*SCALE),isqrt(self.hi*SCALE)+1)


def check_construction():
    r=F(16641,56641)
    h=2*F(25800,56641)**3
    s=r*(1-r)-h
    singles=[s/4,s/2,3*s/4]
    w=(2*h-3*r+6*r*r+sum(singles))/3
    doubles=[(r+2*v-sum(singles)-w)/2 for v in singles]
    P=[1-sum(singles)-sum(doubles)-w,singles[2],singles[1],doubles[0],
       singles[0],doubles[1],doubles[2],w]
    N=[None]*8
    for k,val in enumerate(P):
        m=k.bit_count()
        N[7-k]=(1-r)**(3-m)*r**m+r**(3-m)*(1-r)**m+(-1)**m*h-val
    assert sum(N)==1 and min(N)>0
    assert all(sum(z for k,z in enumerate(N) if k>>i&1)==r for i in range(3))
    keep=[1-v/r for v in singles]
    T=prod(keep)
    p=[r*t/T for t in keep]
    q=[1-x for x in p]
    x=[1-2*u for u in p]
    end=[(1-I.make(prod(x)/(v*v)).sqrt())*F(1,2) for v in x]
    zero = 1-sum(p)/2+w/(2*T)
    def colors(u):
        b=[I.make(u)*x for x in end]
        H=[q[j]-b[(j+1)%3]*b[(j+2)%3] for j in range(3)]
        a=[(prod(H)/(H[j]*H[j])).sqrt() for j in range(3)]
        return a,b
    def residual(u):
        a,b=colors(u)
        return prod(a)+prod(b)-zero
    lo,hi=F(0),F(1)
    assert residual(lo).lo>0 and residual(hi).hi<0
    for _ in range(235):
        mid=(lo+hi)/2
        v=residual(mid)
        if v.lo>0:
            lo=mid
        else:
            assert v.hi<0
            hi=mid
    assert residual(lo).lo>0 and residual(hi).hi<0
    a,b=colors(I(I.make(lo).lo,I.make(hi).hi))
    source=[[a[i]*t,b[i]*t,(1-a[i]-b[i])*t,I.make(1-t)] for i,t in enumerate(keep)]
    assert all(v.lo>0 for row in source for v in row)
    table=[I.make(0) for _ in range(8)]
    for labels in product(range(4),repeat=3):
        index=0
        for i in range(3):
            y,z=labels[(i+1)%3],labels[(i+2)%3]
            bit=(3 not in (y,z) and not (y==z and y<2))
            index=2*index+int(bit)
        table[index]+=prod(row[j] for row,j in zip(source,labels))
    for target,cell in zip(P,table):
        assert cell.lo<=target*SCALE<=cell.hi
        assert cell.hi-cell.lo<SCALE//10**68
    print('PASS: 64 hidden triples, all eight exact target cells enclosed to width < 1e-68')
    print('interpolation parameter in [n/2^235,(n+1)/2^235], n =',lo*2**235)


if __name__=='__main__':
    certify_polynomial()
    check_construction()
