"""Verify a fixed two-branch slab certificate by two independent K223 counters."""
from collections import Counter
from fractions import Fraction as F
from math import lcm


def bounds(z):
    r,h=z*z/(1+z*z),z/(1+z*z)
    return r,h*h*(1-2*h),3*r*r-2*h**3


def verify(lo,hi,eps,witness,tight,independent):
    if independent:
        from round14_interval import coefficients as count
    else:
        from round14_replay import atom_scores as count
    r0,q0,t0=bounds(lo)
    r1,q1,t1=bounds(hi)
    sym,gram,meanlo,meanhi,pos,total=(Counter() for _ in range(6))
    assert F(64,100)<lo<hi<F(66,100) and eps>0
    for (tag,key),weight in witness:
        assert type(weight) is int and (tag=='sym' or weight>=0)
        if tag==('sumhi' if tight else 'sumlo'):
            assert key in range(32)
            for code in (3,5,6):
                total['cap',code,key]+=weight
            total['budget',key]+=weight
        else:
            d={'sym':sym,'gram':gram,'meanlo':meanlo,'meanhi':meanhi,'cap':pos}[tag]
            if tag!='gram':
                assert key[0] in {'sym':('sym',),'meanlo':('mean',),'meanhi':('mean',),
                                  'cap':('cap','budget')}[tag]
            d[key]+=weight
    L=(t0+3*q0 if tight else t1+3*q1)-eps
    sign=-1 if tight else 1
    recipes=[
        ((sym.items(),[],gram.items()),(1,0,0,0)),
        ((meanlo.items(),[],[]),(1,r0,0,0)),
        ((meanhi.items(),[],[]),(-1,-r1,0,0)),
        (([],pos.items(),[]),(1,0,q0,t1)),
        (([],total.items(),[]),(sign,0,0,sign*L)),
    ]
    den=lcm(*(F(x).denominator for _,values in recipes for x in values))
    sums=[0]*1897
    for w,values in recipes:
        weight=[int(x*den) for x in values]
        rows=count(w)
        assert len(rows)==1897
        for i,row in enumerate(rows):
            sums[i]+=sum(x*y for x,y in zip(row,weight,strict=True))
    assert max(sums)<0,(lo,hi,eps,tight,max(sums))
    return max(sums),den


if __name__=='__main__':
    import sys
    from round17_slabs import SLABS
    independent='--independent' in sys.argv
    blocks=sorted((F(a),F(b),F(e),ww) for a,b,e,ww in SLABS)
    assert blocks and blocks[0][0]==F(6499,10000) and blocks[-1][1]==F(129999,200000)
    for (a,b,_,_),(c,d,_,_) in zip(blocks,blocks[1:]):
        assert a<c<=b<=d
    for a,b,e,ww in blocks:
        assert len(ww)==2
        margins=[F(*verify(a,b,e,w,t,independent)) for t,w in enumerate(ww)]
        print(a,b,'branch maxima',*margins)
    print('strict orbit signs',2*1897*len(blocks))
