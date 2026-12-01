"""Independent primal replay on triangular simplexes; all tests use integers."""

from itertools import combinations


DEN = 6000 * 2**18
UNIT = ((DEN,0,0),(0,DEN,0),(0,0,DEN))


def split(simplex):
    def distance(ij):
        i,j = ij
        return sum((a-b)**2 for a,b in zip(simplex[i],simplex[j]))
    i,j = max(combinations(range(3),2), key=distance)
    a,b = simplex[i],simplex[j]
    assert a != b and all((x+y)%2 == 0 for x,y in zip(a,b))
    mid = tuple((x+y)//2 for x,y in zip(a,b))
    return (a,mid,simplex[3-i-j]), (mid,b,simplex[3-i-j])


def possible(atoms, t):
    # Vertices of the probability simplex intersected by mean cost <= T:
    # the low-cost atoms, plus intersections of one high/low edge with T.
    low = [(x,y,t-c) for x,y,c in atoms if c<=t]
    high = [(x,y,c-t) for x,y,c in atoms if c>t]
    directions = [(x,y) for x,y,_ in low]
    for x,y,a in low:
        for u,v,b in high:
            directions.append((b*x+a*u,b*y+a*v))
    # These are displacement vectors from (M,M); each omitted denominator
    # is positive. Their hull reaches the closed positive quadrant iff
    # one vertex does or a segment between opposing side quadrants does.
    if any(x>=0 and y>=0 for x,y in directions):
        return True
    right = [(x,y) for x,y in directions if x>0 and y<0]
    left = [(x,y) for x,y in directions if x<0 and y>0]
    return any(x*v>=y*u for x,y in right for u,v in left)


def run(k, m, t):
    # With all three labels common, permute their names to order p.
    # This chamber has three rational vertices; q is fully unrestricted.
    chamber = (UNIT[0],(DEN//2,DEN//2,0),(DEN//3,)*3)
    todo = [(chamber if k==3 else UNIT,UNIT,False)]
    leaves = 0
    while todo:
        p,q,turn = todo.pop()
        leaves += 1
        if max(sum(a[i]*b[i] for i in range(k)) for a in p for b in q) < m*DEN:
            continue
        pcols, qcols = list(zip(*p)), list(zip(*q))
        atoms = [(max(pcols[i])-m, max(qcols[i])-m, min(pcols[i])*min(qcols[i]))
                 for i in range(k)]
        atoms.extend((max(col)-m,-m,0) for col in pcols[k:])
        atoms.extend((-m,max(col)-m,0) for col in qcols[k:])
        atoms.append((-m,-m,0))
        if not possible(atoms,t):
            continue
        leaves -= 1
        if turn:
            todo.extend((p,child,False) for child in split(q))
        else:
            todo.extend((child,q,True) for child in split(p))
    return leaves


if __name__ == "__main__":
    for m,t in ((227*DEN//800,93*DEN**2//2000),
                (143*DEN//500,6*DEN**2//125)):
        print("Primal simplex leaves by common support size:",
              [run(k,m,t) for k in range(4)], flush=True)
