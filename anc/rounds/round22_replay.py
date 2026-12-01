"""Independent rational verification of a streamed binary subdivision proof.

Run round22_certificate.py --stream | round22_replay.py using Python -B.
The caller supplies candidate scores and split/leaf instructions only.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt, lcm
import sys


def clip(poly, signed):
    if not poly:
        return []
    result=[]
    v=poly[-1]
    dv=signed(*v)
    for w in poly:
        dw=signed(*w)
        if dv*dw<0:
            result.append(tuple((a*dw-b*dv)/(dw-dv) for a,b in zip(v,w)))
        if dw>=0:
            result.append(w)
        v,dv=w,dw
    return result


@lru_cache(maxsize=20000)
def distributions(left,right,v0,v1,mean_min,mean_max,rises):
    # Direct clipping in the two coordinates (success at S=0, success at S=1).
    polygon=[(Q(0),v0),(Q(1),v0),(Q(1),v1),(Q(0),v1)]
    ta,tb=(left,right) if rises else (right,left)
    polygon=clip(polygon,lambda x,y:(y-x) if rises else (x-y))
    polygon=clip(polygon,lambda x,y:mean_max-((1-ta)*x+ta*y))
    polygon=clip(polygon,lambda x,y:(1-tb)*x+tb*y-mean_min)
    encoded=set()
    for sign in (-1,1):
        part=clip(polygon,lambda x,y:sign*(x+y-1))
        for x,y in part:
            for pair in [min(x,y),max(0,x+y-1)]:
                # Use a different mask order: 00, 01, 10, 11.
                p=(1-x-y+pair,y-pair,x-pair,pair)
                assert min(p)>=0 and sum(p)==1
                den=lcm(*(w.denominator for w in p))
                encoded.add(tuple(int(w*den) for w in p))
    return sorted(encoded)


@lru_cache(None)
def upper_caps(l,u):
    def lower_sqrt_cube(r):
        z=(r*(1-r))**3
        n=isqrt(z.numerator*z.denominator*10**48)
        return Q(n,z.denominator*10**24)
    q=l*(1-l)-2*lower_sqrt_cube(l)+Q(3,10000)
    k=3*u*u-2*lower_sqrt_cube(u)+Q(4,10000)
    return q,k


@lru_cache(maxsize=40000)
def entries(t,s):
    a,b,c,d,m=s
    table=[]
    for B,C in product(range(4),repeat=2):
        # Success counts in each selector branch. Both k and the pair-only
        # cells are recovered here from intersections of pairs.
        weights=(t.denominator-t.numerator,t.numerator)
        bm=sum(w*((B>>idx)&1) for w,idx in zip(weights,(1,0)))
        cm=sum(w*((C>>idx)&1) for w,idx in zip(weights,(1,0)))
        joint=sum(w*((B&C)>>idx&1) for w,idx in zip(weights,(1,0)))
        zero=(a+d)*joint
        one=(c+d)*bm+(b+d)*cm-(b+c)*joint-m*t.denominator
        table.append(min(zero,one))
    return table


def replay(lines):
    stack=[((Q(0),Q(1,4),Q(0),Q(47,160)),(Q(1,2),Q(1),Q(1,2),Q(149,500)))]
    leaves=empty=signs=0
    min_normalized=Q(1)
    for line in lines:
        op,*args=line.split()
        lo,hi=stack.pop()
        if op=='S':
            axis,=map(int,args)
            assert 0<=axis<4
            right=list(lo)
            left=list(hi)
            left[axis]=right[axis]=(lo[axis]+hi[axis])/2
            stack.extend([(tuple(right),hi),(lo,tuple(left))])
            continue
        assert op=='L'
        leaves+=1
        ml,mh=lo[3]-Q(1,10000),hi[3]+Q(1,10000)
        p=distributions(lo[0],hi[0],lo[1],hi[1],ml,mh,True)
        z=distributions(lo[0],hi[0],lo[2],hi[2],ml,mh,False)
        if args==['empty']:
            assert not p or not z
            empty+=1
            continue
        assert p and z
        s=tuple(map(int,args))
        assert len(s)==5 and min(s)>=0 and sum(s[:4])>0
        q,k=upper_caps(lo[3],hi[3])
        target=q*sum(s[:3])+k*s[3]-ml*s[4]
        for t in [lo[0],hi[0]]:
            mat=entries(t,s)
            for y in z:
                v=[sum(x*w for x,w in zip(mat[i:i+4],y)) for i in range(0,16,4)]
                dy=t.denominator*sum(y)
                for x in p:
                    den=dy*sum(x)
                    num=sum(i*j for i,j in zip(v,x))
                    margin=num*target.denominator-den*target.numerator
                    assert margin>0
                    norm=den*target.denominator*sum(s[:4])
                    if margin*min_normalized.denominator<norm*min_normalized.numerator:
                        min_normalized=Q(margin,norm)
                    signs+=1
    assert not stack
    print('replay:',leaves,'leaves,',empty,'empty,',signs,'strict checks')
    print('least normalized vertex margin:', min_normalized)


if __name__=='__main__':
    replay(sys.stdin)
