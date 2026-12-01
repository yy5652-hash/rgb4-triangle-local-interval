"""Find dual scores for the one-binary-source relaxation. Floating discovery only."""
import itertools
from collections import Counter
import numpy as np
from scipy.optimize import linprog


def features(a, b, c):
    return [(1-a)*b*c, a*(1-b)*c, a*b*(1-c), max(a+b+c-1, 0), -a]


def costs(t):
    return np.array([[(1-t)*np.array(features(a, b & 1, c & 1))
                      + t*np.array(features(a, b >> 1, c >> 1))
                      for a in (0, 1)] for b, c in itertools.product(range(4), repeat=2)])


def row_vertices(t0, t1, l, u, rlo, rhi, increasing):
    # Polygons in (success at S=0, success at S=1). Also cut at x+y=1.
    tmin, tmax = (t0,t1) if increasing else (t1,t0)
    lines = [(-1,0,0),(1,0,1),(0,-1,-l),(0,1,u),
             (1-tmin,tmin,rhi),(tmax-1,-tmax,-rlo),
             (1,-1,0) if increasing else (-1,1,0)]
    out=set()
    for (a,b,c),(d,e,f) in itertools.combinations(lines+[(1,1,1)],2):
        det=a*e-b*d
        if abs(det)<1e-14:
            continue
        x,y=(c*e-b*f)/det,(a*f-c*d)/det
        if any(j*x+k*y>v+1e-11 for j,k,v in lines):
            continue
        for both in (max(0,x+y-1),min(x,y)):
            out.add(tuple(round(v,13) for v in (1-x-y+both,x-both,y-both,both)))
    return np.array(sorted(out))


def vertices(lo,hi,rlo,rhi):
    return (row_vertices(lo[0],hi[0],lo[1],hi[1],rlo,rhi,True),
            row_vertices(lo[0],hi[0],lo[2],hi[2],rlo,rhi,False))


def solve(lo, hi, rlo, rhi, q, cap):
    bp, cp = vertices(lo,hi,rlo,rhi)
    if len(bp)==0 or len(cp)==0:
        return 1, ()
    weights = np.einsum('ib,jc->ijbc',bp,cp).reshape(-1,16)
    # A common affine minorant for each endpoint of t. The cap margin is shared.
    n = 5+32+1
    rows = []
    for h,t in enumerate([lo[0],hi[0]]):
        cost = costs(t)
        block = slice(5+16*h,21+16*h)
        for a in (0,1):
            rez = np.zeros((16,n))
            rez[:,:5] = -cost[:,a,:]
            rez[:,block] = np.eye(16)
            rows.extend(rez)
        rez = np.zeros((len(weights),n))
        rez[:,:5] = [q,q,q,cap,-rlo]
        rez[:,block] = -weights
        rez[:,-1] = 1
        rows.extend(rez)
    objective=np.zeros(n)
    objective[-1]=-1
    ans=linprog(objective,np.array(rows),np.zeros(len(rows)), A_eq=[[1,1,1,1]+[0]*(n-4)],
                b_eq=[1],bounds=[(0,1)]*4+[(0,3)]+[(None,None)]*33,method='highs')
    assert ans.success,ans.message
    return ans.x[-1],tuple(map(int,np.rint(10000*ans.x[:5])))


# At each leaf first try an existing integer score. A point LP is used only
# to suggest additional scores. Fractions and independent checks come later.
def quick_margin(lo,hi,rlo,rhi,q,cap,scores):
    ps,qs=vertices(lo,hi,rlo,rhi)
    if not len(ps) or not len(qs):
        return 1,-1
    directions=np.array(scores).T / 10000
    target=np.array([q,q,q,cap,-rlo])@directions
    res=np.full(len(scores),1.)
    weights=np.einsum('ib,jc->ijbc',ps,qs).reshape(-1,16)
    for t in (lo[0],hi[0]):
        minimum=(costs(t)@directions).min(axis=1)
        res=np.minimum(res,(weights@minimum).min(axis=0)-target)
    key=np.argmax(res)
    return res[key],key


def split_axis(depth):
    special=(11,15,19,23,27,31,35,39)
    if depth in special:
        return 3
    return (depth-sum(d<depth for d in special))%3


EPS=1/10000
INTERFERENCE=1/5000


def cap_bounds(l,u):
    def h(r):
        return (r*(1-r))**.5
    return (l*(1-l)-2*h(l)**3+EPS+INTERFERENCE,
            3*u*u-2*h(u)**3+2*EPS+INTERFERENCE)


def build():
    scores=[(5000,0,0,5000,0),(0,5000,5000,0,2500),(4000,0,2000,4000,2400)]
    stack=[((0,.25,0,47/160),(.5,1,.5,149/500),0)]
    leaves=Counter()
    maxdepth=0
    while stack:
        lo,hi,depth=stack.pop()
        rl,ru=lo[3]-EPS,hi[3]+EPS
        q,cap=cap_bounds(lo[3],hi[3])
        margin,key=quick_margin(lo,hi,rl,ru,q,cap,scores)
        if margin<.000015 and depth>=10:
            mid=tuple((a+b)/2 for a,b in zip(lo,hi))
            pm,_=quick_margin(mid,mid,rl,ru,q,cap,scores)
            if pm<.00022:
                rm=(lo[3]+hi[3])/2
                qm,km=cap_bounds(rm,rm)
                _,new=solve(mid,mid,rm-EPS,rm+EPS,qm,km)
                if new and new not in scores:
                    scores.append(new)
                    margin,key=quick_margin(lo,hi,rl,ru,q,cap,scores)
        if margin>=.000015:
            leaves[key]+=1
            maxdepth=max(maxdepth,depth)
            continue
        if depth>=42:
            raise ArithmeticError((lo,hi,margin))
        axis=split_axis(depth)
        m=(lo[axis]+hi[axis])/2
        a,b=list(lo),list(hi)
        a[axis]=b[axis]=m
        stack.extend([(tuple(a),hi,depth+1),(lo,tuple(b),depth+1)])
    print('leaves',sum(leaves.values()),'depth',maxdepth,'used scores',len(leaves)-(-1 in leaves))
    for i in sorted(leaves):
        if i>=0:
            print(scores[i])


if __name__=='__main__':
    build()
