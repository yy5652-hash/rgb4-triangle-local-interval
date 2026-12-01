"""Integer interval certificate. Run with the project python -B; standard library."""
from fractions import Fraction
from itertools import product

SCALE = 10**65


class Box:
    """Closed integer interval in units of 1/SCALE; every quotient rounds out."""
    def __init__(self, low, high):
        assert low <= high
        self.lo, self.hi = low, high

    def __add__(self, y):
        if isinstance(y, Jet):
            return NotImplemented
        y = box(y)
        return Box(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if isinstance(y, Jet):
            return NotImplemented
        y = box(y)
        v = [a*b for a in (self.lo,self.hi) for b in (y.lo,y.hi)]
        return Box(min(v)//SCALE, -((-max(v))//SCALE))

    __rmul__ = __mul__

    def inverse(self):
        assert self.lo*self.hi > 0
        return Box(SCALE**2//self.hi, -((-SCALE**2)//self.lo))

    def __truediv__(self, y):
        if isinstance(y, Jet):
            return NotImplemented
        return self * box(y).inverse()

    def __rtruediv__(self, y):
        return self.inverse()*y

    def __repr__(self):
        return f'[{self.lo/SCALE:.13g},{self.hi/SCALE:.13g}]'


def box(a, b=None):
    if isinstance(a,Box):
        assert b is None
        return a
    l, h = Fraction(a)*SCALE, Fraction(a if b is None else b)*SCALE
    return Box(l.numerator//l.denominator, -((-h.numerator)//h.denominator))


class Jet:
    """Constant, linear and quadratic coefficients of one Taylor direction."""
    def __init__(self, value, slope=0, quadratic=0):
        self.v, self.d, self.e = map(box,(value,slope,quadratic))

    def __add__(self, y):
        y = jet(y)
        return Jet(self.v+y.v,self.d+y.d,self.e+y.e)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v,-self.d,-self.e)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        y = jet(y)
        return Jet(self.v*y.v,self.v*y.d+self.d*y.v,
                   self.v*y.e+self.d*y.d+self.e*y.v)

    __rmul__ = __mul__

    def inverse(self):
        v = self.v.inverse()
        d = -self.d*v*v
        return Jet(v,d,-v*(self.e*v+self.d*d))

    def __truediv__(self, y):
        return self*jet(y).inverse()

    def __rtruediv__(self, y):
        return self.inverse()*y


def jet(x):
    return x if isinstance(x,Jet) else Jet(x)


def target(x):
    den = 1+x*x
    r, root = x*x/den, x/den
    q = root*root*(1-2*root)
    return r,q,3*r*r-2*root*root*root


def symmetric(x,a):
    r,q,T = target(x)
    b = (r-a*a)/(2*a)
    c = 1-a-b
    w = (T-3*q)/(2*r)
    z = (q+(r-(a+b)*(a+b))*w)/(c*c)
    s = (1-z-w)/2
    st = q/(a*b)
    return st*(1-a)+c*z+(a+b)*w-r, st/s, (b,c,s,z,w)


def solve(M,v):
    """Interval Gauss-Jordan with a nonzero pivot in every column."""
    n = len(v)
    A = [[box(x) for x in row]+[box(y)] for row,y in zip(M,v)]
    for j in range(n):
        i = max(range(j,n),key=lambda k: min(abs(A[k][j].lo),abs(A[k][j].hi))
                if A[k][j].lo*A[k][j].hi>0 else 0)
        A[j],A[i] = A[i],A[j]
        pivot = A[j][j]
        assert pivot.lo*pivot.hi>0
        A[j] = [x/pivot for x in A[j]]
        for k in range(n):
            if k!=j:
                v = A[k][j]
                A[k] = [x-v*y for x,y in zip(A[k],A[j])]
    return [row[-1] for row in A]


def root_box():
    X = box('.644939739','.644939750')
    A = box('.4585870','.4585877')
    assert target(box('.644939739'))[0].hi < box('.29375901').lo
    assert symmetric(X,box('.4585870'))[0].hi < 0 < symmetric(X,box('.4585877'))[0].lo
    gx,tx,_ = symmetric(Jet(X,1),Jet(A))
    ga,ta,_ = symmetric(Jet(X),Jet(A,1))
    assert ga.d.lo>0 and (tx.d-ta.d*gx.d/ga.d).lo>0
    assert min(v.lo for v in symmetric(X,A)[2])>0
    assert symmetric(X,A)[1].lo>0
    # At each x endpoint isolate a(x) by signed bisection, then compare t with 1.
    L,R = '.64493974881247','.64493974881254'
    for end,below in [(L,True),(R,False)]:
        l,h = A.lo,A.hi
        for _ in range(80):
            m = (l+h)//2
            g = symmetric(box(end),Box(m,m))[0]
            if g.hi<0:
                l=m
            elif g.lo>0:
                h=m
            else:
                raise ArithmeticError('unresolved point')
        t = symmetric(box(end),Box(l,h))[1]
        assert (t.hi<SCALE if below else t.lo>SCALE)
    X = box(L,R)
    A = box('.458587362845','.458587362849')
    assert symmetric(X,Box(A.lo,A.lo))[0].hi<0<symmetric(X,Box(A.hi,A.hi))[0].lo
    r=target(X)[0]
    # Use monotonicity for the tightest image bounds.
    assert target(box(L))[0].lo>box('.2937590160251').hi
    assert target(box(R))[0].hi<box('.2937590160253').lo
    return X,A


def cells(p,b,B,s,S,z,x,h):
    a,A=p+h,p-h
    c,C=1-a-b,1-A-B
    w=1-s-S-z
    m0=a*A+b*A+a*B
    m1=S*(1-A)+z*C+w*(1-C)  # Y leaf
    m2=s*(1-a)+z*c+w*(1-c)  # X leaf
    triple=w*m0
    d0=c*C*z+(1-c)*(1-C)*w-triple
    d1=s*b*A
    d2=S*a*B
    r,q,T=target(x)
    return [m0-r,m1-r,m2-r,d0-q,d1-q,d2-q,d0+d1+d2+2*triple-T]


def score_vector(bits):
    a,b,c = bits
    t = a*b*c
    d0,d1,d2 = b*c-t,a*c-t,a*b-t
    return [d0,d1+d2,d0+d1+d2+2*t,-a,-b-c]


EDGES = [[[1,1,0],[1,0,0],[0,0,0]],
         [[0,0,0,1],[0,1,0,1],[0,1,1,0]],
         [[0,1,1],[0,0,0],[0,0,1],[1,1,0]]]


def type_scores(weights,i):
    j,k=(i+1)%3,(i+2)%3
    p,v=weights[j],weights[k]
    tables={}
    for u in product((0,1),repeat=len(p)):
        for a in product((0,1),repeat=len(v)):
            score=[box(0) for _ in range(5)]
            for y,z in product(range(len(p)),range(len(v))):
                bits=[0]*3
                bits[i],bits[j],bits[k]=u[y],EDGES[j][y][z],a[z]
                values=score_vector(bits)
                for n,f in enumerate(values):
                    score[n]+=p[y]*v[z]*f
            tables[u,a]=score
    old=[(tuple(row),col) for row,col in zip(EDGES[i],zip(*EDGES[k]))]
    return tables,old


def dot(l,r):
    return sum((a*b for a,b in zip(l,r)),box(0))


def certify():
    x,a=root_box()
    b,c,s,z,w=symmetric(x,a)[2]
    r,q,T=target(x)
    weights=[[a,b,c],[a,b,c],[s,s,z,w]]
    tables=[type_scores(weights,i) for i in range(3)]
    rows=[]
    for i,indices in [(0,[1,2]),(2,[2,3])]:
        vals,old=tables[i]
        for n in indices:
            rows.append([h-l for h,l in zip(vals[old[n]],vals[old[0]])])
    dual=solve(rows+[[1,2,1,0,0]],[0,0,0,0,1])
    l0,l,tau,alpha,beta=dual
    assert min(v.lo for v in dual)>0
    minimum=[]
    for vals,old in tables:
        baseline=dot(vals[old[0]],dual)
        gaps=[dot(vec,dual)-baseline for key,vec in vals.items() if key not in old]
        assert min(g.lo for g in gaps)>box('.000009').hi
        minimum.append(min(g.lo for g in gaps)/SCALE)
        # Any one-bit flip of a baseline type must leave the tie set.
        for u,v in old:
            assert all(sum(a!=b for a,b in zip(u+v,U+V))>1 for U,V in old if (u,v)!=(U,V))
    flips=[]
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        for u,v in product(range(len(weights[i])),range(len(weights[j]))):
            gain=box(0)
            for h,prob in enumerate(weights[k]):
                bits=[0]*3
                bits[i],bits[j],bits[k]=EDGES[i][u][v],EDGES[j][v][h],EDGES[k][h][u]
                before=dot(score_vector(bits),dual)
                bits[i]=1-bits[i]
                gain+=prob*(dot(score_vector(bits),dual)-before)
            flips.append(gain)
    assert len(flips)==33 and all(g.lo>box('.0001').hi for g in flips)
    def phi(x):
        r,q,t=target(x)
        return (l0+2*l)*q+tau*t-(alpha+2*beta)*r
    for i in range(64):
        domain=box(Fraction(6449,10000)+Fraction(i,3200),
                   Fraction(6449,10000)+Fraction(i+1,3200))
        assert phi(Jet(domain,1)).d.hi < 0
    assert target(box('.6649'))[0].lo>box('.304').hi
    Fstar=phi(x)
    floor=min(dot(score_vector(bits),dual).lo for bits in product((0,1),repeat=3))
    ref=box(Fraction(129,200))
    loss=Fstar-phi(ref)
    assert loss.lo>box('.000018').hi
    bound=loss/(Fstar-Box(floor,floor))
    assert bound.lo>box('.00032').hi

    # The seven constraints have six weight coordinates and the unknown x.
    variables=[a,b,b,s,s,z,x]
    def evaluate(speeds,h_speed):
        return cells(*(Jet(v,d) for v,d in zip(variables,speeds)),Jet(0,h_speed))
    columns=[[y.d for y in evaluate([int(j==i) for j in range(7)],0)] for i in range(7)]
    M=list(zip(*columns))
    speed=solve(M,[-y.d for y in evaluate([0]*7,1)])
    correction=solve(M,[-y.e for y in evaluate(speed,1)])
    # Symmetry proves speed[-1]=0 exactly. Compute r'' in the h coordinate.
    assert speed[-1].lo<=0<=speed[-1].hi
    r_second=2*target(Jet(x,0,correction[-1]))[0].e
    assert r_second.lo>box('-2.05').hi and r_second.hi<box('-2.02').lo
    print('x*, r*, a*',x,r,a)
    print('dual',dual,'320 type profiles; nonreference gaps >=',minimum)
    print('33 conditional flip costs > 1/10000')
    print('referee score gap',loss,'P(at least two exceptions) >=',bound)
    print('asymmetric saturated branch second derivative in r',r_second)


if __name__=='__main__':
    certify()
