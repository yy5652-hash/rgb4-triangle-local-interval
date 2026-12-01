"""Exact dual verifier for unrestricted RGB4. Only standard-library arithmetic."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from round7_web import (REPS,ORB,SIZES,INDEX,edge,parts,PAIR,TRI,SINGLE,
                        moment_row,full_blocks)

SCALE=10**12
PAIR_ROW=moment_row(PAIR)
TRI_ROW=moment_row(TRI)
SINGLE_ROW=moment_row(SINGLE)
DISJOINT=[]
for g in REPS:
    ps=parts(g)
    if len(ps)>1 and any(h.bit_count()==1 for h in ps):
        h=next(h for h in ps if h.bit_count()==1)
        DISJOINT.append((moment_row(g),moment_row(g^h)))

def observed(g,edges):
    return sum(1<<k for k,e in enumerate(edges) if g&e)

def wing(x):
    return [edge(x,x+2),edge(x,4),edge(x,5),edge(x+2,4),edge(x+2,5)]

@lru_cache(maxsize=1)
def graph_events():
    triangles=[[edge(x,x+2),edge(x+2,x+4),edge(x,x+4)] for x in (0,1)]
    wings=[wing(x) for x in (0,1)]
    return [[tuple(observed(g,edges) for edges in triangles+wings)
             for g in ORB[rep]] for rep in REPS]

def gram(vectors,n):
    assert all(len(v)==n for v in vectors)
    return [[sum(v[i]*v[j] for v in vectors) for j in range(n)] for i in range(n)]

def reflect_contribution(blocks):
    # Numerators on scale SCALE^2. Covariance block [1,mu';mu,H].
    out=[0]*len(REPS)
    assert len(blocks)==8
    for pattern,vecs in zip(full_blocks(),blocks[:6]):
        z=gram(vecs,16)
        for i in range(16):
            for j in range(16):
                out[pattern[i][j]]+=z[i][j]
    double=gram(blocks[6],31)
    cov=gram(blocks[7],9)
    for k,events in enumerate(graph_events()):
        for i,j,a,b in events:
            if a and b:
                out[k]+=double[a-1][b-1]
            out[k]+=cov[0][0]+2*cov[0][i+1]+cov[i+1][j+1]
    return out

def dual_terms(witness):
    coupling,positivity,sectors=witness
    assert len(coupling)==38 and len(positivity)==64 and min(positivity)>=0
    assert len(sectors)==2
    return [reflect_contribution(blocks) for _,blocks in sectors]

def coefficients(witness,baseline,t):
    coupling,positivity,sectors=witness
    r=t*t/(1+t*t)
    target=[(t**(k.bit_count())+(-1)**k.bit_count()*t**(3-k.bit_count()))**2/(1+t*t)**3 for k in range(8)]
    T=3*r*r-2*(t/(1+t*t))**3
    # Split the constant equally between the two normalized sectors at return.
    const=-2*r*r*coupling[0]-T*coupling[1]
    h=[[0]*8 for _ in range(8)]
    hy=[[0]*8 for _ in range(8)]
    mu=[0]*8
    for i in range(8):
        for j in range(i+1):
            a=coupling[2+i*(i+1)//2+j]
            h[i][j]-=a
            hy[7-i][7-j]+=a
            mu[j]+=a*target[i]
            mu[i]+=a*target[j]
            const-=a*target[i]*target[j]
    for i in range(8):
        for j in range(8):
            a=positivity[8*i+j]
            h[i][j]-=a
            mu[j]+=a*target[i]
    by_sector=[]
    for s,(direct,_) in enumerate(sectors):
        assert len(direct)==len(DISJOINT)+2
        # Direct normalization is identically satisfied by each extreme orbit.
        const-=direct[1]*r
        vals=[]
        for k,events in enumerate(graph_events()):
            v=F(baseline[s][k],SCALE)
            v+=coupling[0]*PAIR_ROW[k]+coupling[1]*([TRI_ROW[k],3*PAIR_ROW[k]-TRI_ROW[k]][s])
            v+=direct[1]*SINGLE_ROW[k]
            v+=sum(a*(left[k]-r*right[k]) for a,(left,right) in zip(direct[2:],DISJOINT))
            if s==0:
                v+=sum(mu[i]+h[i][j] for i,j,_,_ in events)
            else:
                v+=sum(hy[i][j] for i,j,_,_ in events)
            vals.append(v/SIZES[k])
        by_sector.append(vals)
    return [[(v+const/2)/SCALE for v in row] for row in by_sector]

def bernstein_bounds(first,second,left,right):
    # Clearing denominators gives degree 12 per fixed dual, 13 after blending.
    degree=13
    bases=[dual_terms(w) for w in (first,second)]
    ts=[left+(right-left)*F(k,degree) for k in range(degree+1)]
    a=[[comb(degree,j)*F(k,degree)**j*(1-F(k,degree))**(degree-j)
        for j in range(degree+1)] for k in range(degree+1)]
    sampled=[]
    for t in ts:
        z=(t-left)/(right-left)
        xx,xy=coefficients(first,bases[0],t)
        yx,yy=coefficients(second,bases[1],t)
        sampled.append([((1-z)*x+z*y)*(1+t*t)**6 for x,y in zip(xx+xy,yx+yy)])
    # Gauss-Jordan interpolation. The collocation matrix is nonsingular.
    for k in range(degree+1):
        diag=a[k][k]
        a[k]=[v/diag for v in a[k]]
        sampled[k]=[v/diag for v in sampled[k]]
        for j in range(degree+1):
            if j!=k and (v:=a[j][k]):
                a[j]=[x-v*y for x,y in zip(a[j],a[k])]
                sampled[j]=[x-v*y for x,y in zip(sampled[j],sampled[k])]
    n=len(REPS)
    return [max(c[:n])+max(c[n:]) for c in sampled]

if __name__=='__main__':
    from round7_weights import KNOTS,WEIGHTS
    assert (KNOTS[0],KNOTS[-1])==(66040,66123)
    assert len(KNOTS)==len(WEIGHTS) and all(a<b for a,b in zip(KNOTS,KNOTS[1:]))
    controls=[z for i in range(len(KNOTS)-1) for z in
              bernstein_bounds(WEIGHTS[i],WEIGHTS[i+1],F(KNOTS[i],100000),F(KNOTS[i+1],100000))]
    assert max(controls)<-F(6,10**8)
    print(len(controls),'exact negative controls; maximum scaled bound',float(max(controls)))
