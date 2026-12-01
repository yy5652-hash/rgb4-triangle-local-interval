"""Verify a compact bank of binary-source score inequalities using exact arithmetic."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt, lcm
import sys

from round22_search import quick_margin, split_axis

# Every row is (d_A,d_B,d_C,k,-EA multiplier magnitude). Scaling is immaterial.
SCORES = [
    (5000,0,0,5000,0), (0,5000,5000,0,2500), (4000,0,2000,4000,2400),
    (5000,0,0,5000,1091), (3591,0,2817,3591,2302), (4169,0,1367,4464,2528),
    (4064,0,1604,4332,2504), (0,4148,5485,367,2549), (2184,0,2112,5704,3297),
    (0,4089,5823,87,2447), (4170,0,1009,4821,2639), (4169,0,731,5100,2720),
    (4142,0,96,5762,2905), (4414,0,339,5248,2706), (4263,0,514,5223,2734),
    (0,4184,4828,989,2738), (4217,0,435,5348,2779), (0,4158,4539,1303,2822),
    (0,4301,4477,1222,2805), (4357,0,258,5384,2755), (0,4430,4435,1135,2784),
    (0,4101,5112,787,2673), (4129,0,1006,4865,2660), (4132,0,1157,4711,2613),
    (0,4130,5287,583,2614), (4187,0,842,4970,2679), (0,4178,5021,801,2684),
    (4174,0,922,4904,2663), (4201,0,762,5037,2696), (4031,0,784,5185,2775),
    (4305,0,428,5267,2736), (0,4285,4756,959,2735), (4002,0,622,5376,2835),
    (4451,0,171,5379,2731), (0,4391,4647,962,2739), (4538,0,43,5420,2720),
    (4487,0,85,5427,2727), (2940,0,1023,6037,3254), (3647,0,385,5968,3077),
    (0,3484,4068,2448,3105),
]
EPS = F(1,10000)
D_MAX = F(1,5000)
ROOT = ((F(0),F(1,4),F(0),F(47,160)), (F(1,2),F(1),F(1,2),F(149,500)))


@lru_cache(None)
def caps(l,u):
    def interference_lb(r):
        x = r*(1-r)
        scale=10**18
        return 2*x*F(isqrt(x.numerator*scale**2//x.denominator),scale)
    return l*(1-l)-interference_lb(l)+EPS+D_MAX, 3*u*u-interference_lb(u)+2*EPS+D_MAX


def integers(values):
    den=lcm(*(x.denominator for x in values))
    return tuple(int(x*den) for x in values)


@lru_cache(maxsize=20000)
def vertices(t0,t1,v0,v1,mean_lo,mean_hi,up):
    tsmall,tbig=(t0,t1) if up else (t1,t0)
    planes=[(-1,0,0),(1,0,1),(0,-1,-v0),(0,1,v1),(1-tsmall,tsmall,mean_hi),
            (tbig-1,-tbig,-mean_lo),(1,-1,0) if up else (-1,1,0)]
    planes=[integers(row) for row in planes]
    rows=set()
    for (a,b,c),(d,e,f) in combinations(planes+[(1,1,1)],2):
        den=a*e-b*d
        if not den:
            continue
        x,y=c*e-b*f,a*f-c*d
        if den<0:
            x,y,den=-x,-y,-den
        if any(j*x+k*y>n*den for j,k,n in planes):
            continue
        for both in (max(0,x+y-den),min(x,y)):
            v=(den-x-y+both,x-both,y-both,both)
            assert min(v)>=0 and sum(v)==den
            g=gcd(*v)
            rows.add(tuple(n//g for n in v))
    return sorted(rows)


@lru_cache(maxsize=30000)
def cost(t,score):
    alpha,beta,gamma,delta,m=score
    def scalar(a,b,c):
        return (alpha*(1-a)*b*c+beta*a*(1-b)*c+gamma*a*b*(1-c)
                +delta*max(0,a+b+c-1)-m*a)
    p,n=t.numerator,t.denominator
    return [[min((n-p)*scalar(a,b&1,c&1)+p*scalar(a,b>>1,c>>1) for a in (0,1))
             for c in range(4)] for b in range(4)]


def check(lo,hi,key,bounds):
    low,high=lo[3]-EPS,hi[3]+EPS
    ps=vertices(lo[0],hi[0],lo[1],hi[1],low,high,True)
    qs=vertices(lo[0],hi[0],lo[2],hi[2],low,high,False)
    if not ps or not qs:
        return 0
    if key<0:
        return None
    s=SCORES[key]
    q,k=bounds
    target=sum(s[:3])*q+s[3]*k-s[4]*low
    tests=0
    for t in (lo[0],hi[0]):
        mat=cost(t,s)
        for p in ps:
            v=[sum(x*y[j] for x,y in zip(p,mat)) for j in range(4)]
            rhs=target.numerator*t.denominator*sum(p)
            for z in qs:
                if sum(x*y for x,y in zip(v,z))*target.denominator<=rhs*sum(z):
                    return None
                tests+=1
    return tests


def certify(emit=False):
    stack=[(*ROOT,0)]
    leaves=empty=tests=maxdepth=0
    while stack:
        lo,hi,depth=stack.pop()
        q,k=caps(lo[3],hi[3])
        margin,key=quick_margin(tuple(map(float,lo)),tuple(map(float,hi)),
                                float(lo[3]-EPS),float(hi[3]+EPS),float(q),float(k),SCORES)
        count=None
        if margin>0.000001:
            count=check(lo,hi,key,(q,k))
        if count is not None:
            leaves+=1
            empty+=count==0
            tests+=count
            maxdepth=max(maxdepth,depth)
            if emit:
                print('L',*(SCORES[key] if count else ('empty',)))
            continue
        assert depth<44, (lo,hi)
        axis=split_axis(depth)
        left_hi,right_lo=list(hi),list(lo)
        left_hi[axis]=right_lo[axis]=(lo[axis]+hi[axis])/2
        stack.extend([(tuple(right_lo),hi,depth+1),(lo,tuple(left_hi),depth+1)])
        if emit:
            print('S',axis)
    print('primary:',leaves,'leaves,',empty,'empty,',tests,'strict integer comparisons, depth',maxdepth,
          file=sys.stderr if emit else sys.stdout)


if __name__=='__main__':
    certify('--stream' in sys.argv)
