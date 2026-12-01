"""Independent exact replay. Only the serialized witnesses are shared."""
from fractions import Fraction as F
from functools import cache
from math import comb,lcm
from round14_certificate import KNOTS,WITNESSES

def edges(n):
    return [(i,j) for p,q in ((range(2),range(2,4)),(range(2),range(4,4+n)),
                               (range(2,4),range(4,4+n))) for i in p for j in q]

def lookup(es, selected):
    loc=[es.index(tuple(sorted(pair))) for pair in selected]
    # Grow a block of entries by adding one more input bit.
    result=[0]
    for i in range(len(es)):
        add=sum(1<<j for j,k in enumerate(loc) if i==k)
        result+= [x+add for x in result]
    return result

def orbits(es,generators):
    tables=[]
    for swaps in generators:
        perm={u:v for a,b in swaps for u,v in ((a,b),(b,a))}
        tables.append(lookup(es,[(perm.get(x,x),perm.get(y,y)) for x,y in es]))
    labels=[-1]*(1<<len(es)); sizes=[]; mins=[]
    for g in range(len(labels)):
        if labels[g]>=0: continue
        i=len(sizes); mins.append(g)
        queue=[g]; labels[g]=i
        for h in queue:
            for table in tables:
                k=table[h]
                if labels[k]<0:
                    labels[k]=i; queue.append(k)
        sizes.append(len(queue))
    return labels,sizes,mins

SMALL=edges(2)
BIG=edges(3)
BASIC=[[(0,1)],[(2,3)],[(4,5)],[(0,2),(1,3)]]
ROOT,RS,RMIN=orbits(SMALL,BASIC)
ALL,_,_=orbits(SMALL,BASIC+[[(0,4),(1,5)]])
ATOM,SIZES,_=orbits(BIG,BASIC+[[(5,6)]])
CORE=lookup(BIG,SMALL)
REF=[next(j for j,u in enumerate(RMIN) if ALL[u]==ALL[m]) for m in RMIN]
TRI=[(0,2),(0,4),(2,4)]
@cache
def split(selected):
    vertices=set(x for e in selected for x in e)
    return lookup(BIG,selected), lookup(BIG,[e for e in BIG if not vertices.intersection(e)])

@cache
def fold(index):
    split_types=((2,),(0,),(0,1),(0,2),(0,1,2))[index]
    clone={2*k:2*k+1 for k in split_types}
    fixed=set(range(7))-set(clone)-set(clone.values())
    first=[e for e in BIG if not set(e)&set(clone.values()) and any(x in clone for x in e)]
    base=[e for e in BIG if all(x in fixed for x in e)]
    second=[tuple(clone.get(x,x) for x in edge) for edge in first]
    return lookup(BIG,base),lookup(BIG,first),lookup(BIG,second),1<<len(first)

def atom_scores(w):
    eq,pos,grams=w
    eq=dict(eq); pos=dict(pos)
    assert all(isinstance(n,int) and n>=0 for n in pos.values())
    # Accumulate numerator coefficients by labelled evaluation. Use the
    # normalized probability of an orbit only after summing its members.
    sym=[0]*len(RMIN)
    for key,n in eq.items():
        if key[0]=='sym':
            i=key[1]; j=REF[i]
            assert i!=j
            sym[i]+=n*RS[j]; sym[j]-=n*RS[i]
        else:
            assert key[0]=='mean' and key[1] in (0,1)
    bit0,remote0=split((TRI[0],)); bit1,remote1=split((TRI[1],))
    tri,remote=split(tuple(TRI))
    m0=[eq.get(('mean',0,b),0) for b in range(max(remote0)+1)]
    m1=[eq.get(('mean',1,b),0) for b in range(max(remote1)+1)]
    nrem=max(remote)+1
    for k in pos:
        assert (k[0]=='budget' and len(k)==2) or (k[0]=='cap' and k[1] in (3,5,6))
    cap=[[pos.get(('cap',i,b),0) for i in range(8)] for b in range(nrem)]
    total=[sum(c) for c in cap]
    budget=[pos.get(('budget',b),0) for b in range(nrem)]
    # Precompute weighted squared-test tables for each fixed base assignment.
    groups={}
    for (k,j,v),n in grams:
        _,_,_,d=fold(k)
        assert len(v)==d and isinstance(n,int) and n>=0
        mat=groups.setdefault((k,j),[0]*(d*d))
        for i,x in enumerate(v):
            for t,y in enumerate(v):
                mat[i*d+t]+=n*x*y
    scores=[[0]*4 for _ in SIZES]
    for g,idx in enumerate(ATOM):
        h0=m0[remote0[g]]; h1=m1[remote1[g]]
        b,a=remote[g],tri[g]
        raw=sym[ROOT[CORE[g]]] +h0*bit0[g]+h1*bit1[g]-cap[b][a]-budget[b]*max(0,a.bit_count()-1)
        col=scores[idx]; col[0]+=raw*10**6
        col[1]-=(h0+h1)*10**6
        col[2]+=total[b]*10**6
        col[3]+=budget[b]*10**6
    for k in {k for k,j in groups}:
        base,u,v,d=fold(k)
        matrices=[groups.get((k,j)) for j in range(max(base)+1)]
        for g,idx in enumerate(ATOM):
            mat=matrices[base[g]]
            if mat: scores[idx][0]+=mat[u[g]*d+v[g]]
    return scores

def collocation(a,b):
    # Values at eight rational nodes, followed by exact Gaussian elimination
    # of the Bernstein evaluation matrix. Columns act on both endpoint scores.
    B=[]; V=[]
    for i in range(8):
        x=F(i,7); t=a*(1-x)+b*x; D=1+t*t
        r=t*t/D; root=t/D
        params=[1,r,r*(1-r)*(1-2*root),3*r*r-2*root**3]
        V.append([(1-x)*D**3*p for p in params]+[x*D**3*p for p in params])
        B.append([comb(7,j)*x**j*(1-x)**(7-j) for j in range(8)])
    for i in range(8):
        pivot=B[i][i]
        B[i]=[v/pivot for v in B[i]]; V[i]=[v/pivot for v in V[i]]
        for j in range(8):
            if j!=i and (v:=B[j][i]):
                B[j]=[y-v*z for y,z in zip(B[j],B[i])]
                V[j]=[y-v*z for y,z in zip(V[j],V[i])]
    return [[int(v*lcm(*(y.denominator for y in row))) for v in row] for row in V]

def main():
    assert len(SIZES)==1897 and sum(SIZES)==65536 and len(RS)==354
    knots=list(map(F,KNOTS))
    assert len(knots)==len(WITNESSES)>=2 and knots[-1]==F(16509,25000)
    previous=atom_scores(WITNESSES[0]); n=0
    for a,b,w in zip(knots,knots[1:],WITNESSES[1:]):
        assert a<b
        following=atom_scores(w); rows=collocation(a,b)
        assert max(sum(x*y for x,y in zip(l+r,line)) for l,r in zip(previous,following) for line in rows)<0
        n+=8*len(SIZES); previous=following
    print('Independent labelled-graph replay:',n,'strict signs;',knots[0],'through',knots[-1])

if __name__=='__main__':
    main()
