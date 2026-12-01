"""Exact interval certificate for the four-mask direction-1 source, using integer endpoints."""
from math import isqrt
from fractions import Fraction as Q

GRID=10**28

class I:
    def __init__(self,l,h): self.lo=l;self.hi=h
    @classmethod
    def point(cls,v):
        v=Q(v)*GRID
        return cls(v.numerator//v.denominator,-(-v.numerator//v.denominator))
    def __add__(a,b):
        b=b if isinstance(b,I) else I.point(b)
        return I(a.lo+b.lo,a.hi+b.hi)
    __radd__=__add__
    def __neg__(a):return I(-a.hi,-a.lo)
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        b=b if isinstance(b,I) else I.point(b)
        corners=[x*y for x in (a.lo,a.hi) for y in (b.lo,b.hi)]
        return I(min(corners)//GRID,-(-max(corners)//GRID))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=b if isinstance(b,I) else I.point(b)
        if b.lo<=0:raise ValueError('denominator must be positive')
        return a*I(GRID**2//b.hi,-(-GRID**2//b.lo))
    def sqrt(a):
        if a.lo<0:raise ValueError('negative radicand')
        return I(isqrt(a.lo*GRID),isqrt(a.hi*GRID)+1)

def margins(r):
    a=I.point(Q(45857,100000))+(r-Q(47,160))*Q(8,5)
    b=(r-a*a)/(2*a);d=a+b;c=1-d
    m=2*r*r-r*Q(1,2)
    q=r*(1-r);C=3*m-3*r*r+2*q*q.sqrt()
    w=C/r; y=(m-C)/(a*b); z=(m-d*d*w)/(c*c)
    s=(1-z-w)*Q(1,2)
    # y=s*k and n=c*s*ell, so these margins check both Bernoulli probabilities.
    n=r-d*w-c*z-b*y
    return (a,b,c,w,z,s,y,s-y,n,c*s-n)

def verify():
    lo=I.point(Q(47,160));hi=I.point(Q(29375901,10**8))
    assert lo.lo==lo.hi and hi.lo==hi.hi
    stack=[(lo.lo,hi.hi)]; cells=0; lowest=GRID
    while stack:
        l,h=stack.pop()
        v=min(x.lo for x in margins(I(l,h)))
        if v>0:cells+=1;lowest=min(lowest,v);continue
        mid=(l+h)//2
        if mid==l:raise ArithmeticError('uncertified cell')
        stack.extend(((l,mid),(mid,h)))
    print(f'{cells} rational subintervals; all probability margins >= {lowest}/{GRID}')
if __name__=='__main__':verify()
