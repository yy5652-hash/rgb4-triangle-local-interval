"""Exact binary-edge model. Compute the source weights and contract all 64 cells."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product

r = F(16641,56641)
w = F(4579688459859,10**13)
t = F(25807918789,10**12)
g = r*(1-r)
h_pure = 2*F(25800,56641)**3
strings = list(product((0,1), repeat=2))
words = list(product((0,1), repeat=3))
v = F(0)
q = [1-t-(r-w*t)/(1-w)+v, (r-w*t)/(1-w)-v, t-v, v]
labels = [1,5,7,33,36,37,56]


def solve(lines):
    rows = [[F(x) for x in row] for row in lines]
    n = len(rows[0])-1
    for col in range(n):
        pivot=next(i for i in range(col,len(rows)) if rows[i][col])
        rows[col],rows[pivot]=rows[pivot],rows[col]
        rows[col]=[x/rows[col][col] for x in rows[col]]
        for i in range(len(rows)):
            if i!=col:
                scale=rows[i][col]
                rows[i]=[x-scale*y for x,y in zip(rows[i],rows[col])]
    assert all(not any(row) for row in rows[n:])
    return [rows[i][-1] for i in range(n)]


def raw(label):
    total = dict.fromkeys(words,F(0))
    b,mask=divmod(label,16)
    for i,sel in enumerate((w,1-w)):
        for j,mass in enumerate(q):
            total[(mask>>j&1, strings[b][i], strings[j][i])] += sel*mass
    return total


def model():
    laws=[raw(vtx) for vtx in labels]
    cols=[]
    for law in laws:
        means=[sum(m for word,m in law.items() if word[i]) for i in (0,1)]
        d=[law[tuple(int(j!=i) for j in range(3))] for i in range(3)]
        cols.append([1,*means,*d,sum(d)+2*law[(1,1,1)]])
    h=F(4962022927,5000000000)*h_pure
    target=[1,r,r,g-h,g-h,g-h,3*r*r-h]
    rows=[[*row,target[i]] for i,row in enumerate(zip(*cols))]
    p=solve(rows)
    assert min(p)>0 and min(q)>=0 and sum(q)==sum(p)==1 and 0<h<h_pure
    n={z:sum(x*law[z] for x,law in zip(p,laws)) for z in words}
    assert all(sum(n[z] for z in words if z[i])==r for i in range(3))
    assert all(n[z]==g-h for z in words if sum(z)==2)
    assert sum(n[z] for z in words if sum(z)==2)+2*n[(1,1,1)]==3*r*r-h
    return n,p,h


def observed(n,h):
    # Labels 0 and 3 have zero or two tokens; labels 1,2 are fine +,-.
    # Flags i send their token to station i when 1, to station i+1 when 0.
    result=dict.fromkeys(product(range(4),repeat=3),F(0))
    pos={z:(1-3*r/2 if sum(z)==0 else r/2 if sum(z)==2 else F(0)) for z in words}
    for flags in words:
        tokens=[(1-flags[i-1],flags[i]) for i in range(3)]
        if len(set(flags))==1:
            positive=flags[0]==1
            table=pos if positive else n
            for bits,p in table.items():
                result[tuple(1+(bit if positive else 1-bit) for bit in bits)]+=p/8
        else:
            index=next(i for i,x in enumerate(tokens) if sum(x)==1)
            # At a positive homogeneous history the token is on the right.
            positive=tokens[index]==(0,1)
            for rare,prob in ((0,1-r),(1,r)):
                outputs=[3 if sum(x)==2 else 0 for x in tokens]
                outputs[index]=1+(rare if positive else 1-rare)
                result[tuple(outputs)]+=prob/8
    # Independently square the real Born amplitudes on the eight histories.
    # All cross terms are zero outside all-fine cells; nu scales the cross term.
    nu=h/h_pure
    for labels_,p in result.items():
        sq=F(0)
        for flags in words:
            term=F(1)
            for i,o in enumerate(labels_):
                bits=(1-flags[i-1],flags[i])
                if o in (0,3):
                    term*=int(sum(bits)==(0 if o==0 else 2))
                elif sum(bits)!=1:
                    term=F(0)
                elif (bits==(0,1))==(o==1):
                    term*=1-r
                else:
                    term*=r
            sq+=term/8
        if all(i in (1,2) for i in labels_):
            sq+=(-1)**labels_.count(2)*nu*h_pure/8
        assert p==sq,(labels_,p,sq)
    assert sum(result.values())==1
    return nu


if __name__=='__main__':
    negative,weights,h=model()
    nu=observed(negative,h)
    with localcontext() as ctx:
        ctx.prec=66
        print('visibility',nu,Decimal(nu.numerator)/Decimal(nu.denominator))
    print('vertices',list(zip(labels,weights)),'full cells',64)
