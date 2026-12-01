"""Exact enclosures for the cyclic construction and the graph-density bounds; direct 64-cell replay."""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from itertools import product
from math import isqrt

R = F(16641,56641)
H = F(25800,56641)
W = ((0,1,1,0),(0,0,0,1),(0,1,0,1),(1,0,1,0))


def sqrt_bounds(x, digits=80):
    scale = 10**digits
    k = isqrt((x.numerator*scale**2)//x.denominator)
    return F(k,scale), F(k+1,scale)


def graph_bounds(r):
    # F(2r)=6 a²(1-2a); multiply interval endpoints in the safe directions.
    sl,su = sqrt_bounds(1-3*r)
    al,au = (1+sl)/3,(1+su)/3
    tl,tu = 6*al**2*(1-2*au), 6*au**2*(1-2*al)
    h2=r*(1-r)
    hl,hu=sqrt_bounds(h2)
    qlo,qhi=h2*(1-2*hu),h2*(1-2*hl)
    klo,khi=3*r*r-2*h2*hu,3*r*r-2*h2*hl
    return tl,tu,qlo,qhi,klo,khi


def root_data(a):
    s=2*R*R-R/2
    w=1-2*a
    B=(R-2*a+3*a*a)/2
    c=(s-a*a*w-(1+4*a)*B)/(2*a*a)
    return c*(w-c)-B,c


def bracket():
    l,u=F(45034,100000),F(45035,100000)
    pos=root_data(l)[0]>0
    assert root_data(l)[0]*root_data(u)[0]<0
    for _ in range(270):
        m=(l+u)/2
        if (root_data(m)[0]>0)==pos:
            l=m
        else:
            u=m
    return l,u


def decimal(x):
    return Decimal(x.numerator)/Decimal(x.denominator)


def exact_model(l,u):
    wl,wu=1-2*u,1-2*l
    Bl,Bu=(R-2*u+3*l*l)/2,(R-2*l+3*u*u)/2
    s=2*R*R-R/2
    cl=(s-u*u*wu-(1+4*u)*Bu)/(2*u*u)
    cu=(s-l*l*wl-(1+4*l)*Bl)/(2*l*l)
    bl,bu=wl-cu,wu-cl
    assert 0<bl<bu and 0<cl<cu and Bl>0
    tlo,thi=3*l*l*cl+6*l*Bl,3*u*u*cu+6*u*Bu
    q=H*H-2*H**3
    Dlo,Dhi=s-thi-q,s-tlo-q
    vmin,vmax=1-Dhi/(2*H**3),1-Dlo/(2*H**3)
    upper=1-F(3312,10**8)/(2*H**3)
    assert F(9998247486,10**10)<vmin<vmax<upper<F(999824776,10**9)
    assert upper-vmin<F(28,10**9) and vmax-vmin<F(1,10**75)
    return vmin,vmax,upper


def full_law(a,nu):
    # Each source state carries its fair flag and its conditional graph/XOR label.
    _,c=root_data(a)
    w=1-2*a
    z=(1-(1-2*decimal(R)).sqrt())/2
    masses=[decimal(x)/2 for x in (a,a,w-c,c)] + [z/2,(1-z)/2]
    law={key:Decimal(0) for key in product(range(4),repeat=3)}
    def outcome(x,y):
        if x<4 and y<4: return 1 if W[x][y] else 2   # 1 is label 1_0, 2 label 1_1
        if x>=4 and y>=4: return 2 if x!=y else 1
        return 3 if x<4 else 0
    for i,j,k in product(range(6),repeat=3):
        law[outcome(i,j),outcome(j,k),outcome(k,i)]+=masses[i]*masses[j]*masses[k]
    r=decimal(R)
    def probability(left,right,out):
        if (left,right)==(0,0): return int(out==0)
        if (left,right)==(1,1): return int(out==3)
        if out in (0,3): return 0
        if left==0: return (1-r) if out==1 else r
        return r if out==1 else (1-r)
    err=Decimal(0)
    for key,actual in law.items():
        target=Decimal(0)
        for flags in product(range(2),repeat=3):
            weight=Decimal(1)/8
            for j,obs in enumerate(key):
                weight*=probability(flags[j],1-flags[(j+1)%3],obs)
            target+=weight
        if all(x in (1,2) for x in key):
            target+=nu*decimal(H)**3/4*(-1)**key.count(2)
        err=max(err,abs(target-actual))
    assert err<Decimal('1e-75')
    return err


def check_directed_triples():
    # Maximal disjoint coupling on each unordered pair, including double arcs.
    # A cycle in the skeleton forces majority in at least one traversal.
    for state in product(range(4), repeat=3):   # absent, forward, backward, both
        f=sum(bool(k&1) for k in state)
        b=sum(bool(k&2) for k in state)
        tri=int(all(state))
        assert tri<=int(f>=2)+int(b>=2)
        if 3 not in state:
            open_wedge=int(not tri and max(f,b)==2)
            assert tri+open_wedge==int(f>=2)+int(b>=2)
    # Check the exact relabeling into the inherited asymmetric construction.
    rows,cols=(0,2,1),(1,2,0)
    assert [[W[i][j] for j in cols] for i in rows]==[[1,1,0],[1,0,0],[0,0,0]]
    def mask(bits):
        return sum(b*(4>>i) for i,b in enumerate(bits))
    pairs=[(mask(W[z][i] for i in rows),mask(W[j][z] for j in cols)) for z in range(4)]
    assert pairs==[(3,0),(0,3),(1,1),(6,6)]
    # Independently verify the moment formulas for arbitrary unequal large masses.
    for mass in [(F(4,11),F(2,11),F(3,11),F(2,11)),
                 (F(3,7),F(3,7),F(1,10),F(3,70))]:
        x,y,b,c=mass
        m=j=t=d=F(0)
        for i,k,l in product(range(4),repeat=3):
            v=mass[i]*mass[k]*mass[l]
            a,bb,cc=W[i][k],W[k][l],W[l][i]
            m+=v*a;j+=v*a*bb;t+=v*a*bb*cc;d+=v*(1-a)*bb*cc
        assert m==x*y+(x+y)*(b+c)+2*b*c
        assert d==b*x*y+b*c*(b+c) and j==t+d
        assert t==3*x*y*c+3*(x+y)*b*c


def main():
    check_directed_triples()
    t,_,_,q,_,_=graph_bounds(F(47,160))
    assert t-6*(q+F(1,200000))>F(14,1000)
    t,_,_,q,_,k=graph_bounds(F(147,500))
    assert t-3*q-k>4*F(1,200000)+F(3,2)*F(1,50000)
    t,_,_,q,_,k=graph_bounds(R)
    assert (3*q+k-t)/6<F(57,10**6)
    assert t<3*q+k and H*H==R*(1-R)
    l,u=bracket()
    vlo,vhi,upper=exact_model(l,u)
    with localcontext() as ctx:
        ctx.prec=100
        print('attained visibility', decimal((vlo+vhi)/2))
        print('certified upper threshold',decimal(upper))
        print('64-cell maximum absolute error',full_law((l+u)/2,decimal((vlo+vhi)/2)))
    print('rational graph-density comparisons and all 64 antiparallel motifs passed')


if __name__=='__main__':
    main()
