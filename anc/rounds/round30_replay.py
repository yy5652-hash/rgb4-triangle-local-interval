"""Offline rational replay. Direct node values, then nodal-to-Bernstein conversion."""
from base64 import b85decode
from fractions import Fraction as Q
from itertools import product
from math import isqrt,lcm
import json
import zlib
import argparse

r0=Q(16641,56641)
bits=list(product((0,1),repeat=2))
words=list(product((0,1),repeat=3))
pairs=((0,1),(1,2),(2,0))


def outer_h(r,nu):
    g=r*(1-r)
    den=10**18
    k=isqrt((g.numerator*den**2)//g.denominator)
    assert Q(k,den)**2<=g<Q(k+1,den)**2
    return 2*nu*g*Q(k,den)


def parameters(case,nu,e):
    if case=='point':
        low=high=r0
        lower_h=upper_h=2*nu*Q(25800,56641)**3
        assert Q(25800,56641)**2==r0*(1-r0)
    else:
        low,high=Q(47,160),Q(149,500)
        lower_h,upper_h=[outer_h(z,nu) for z in (low,high)]
        assert 3*nu*Q(9,20)>1 and Q(9,20)**2<low*(1-low)
        assert 6*low>Q(3,2)*(1-2*low)
        assert 6*high-3*nu*Q(9,20)*(1-2*high)<Q(5,4)
    L,U=low-e,high+e
    cap=low*(1-low)-lower_h+e
    roof=3*high**2-upper_h+2*e
    assert (roof+cap)/2<L**2
    top=min(U,(cap+roof)/(2*L))
    feature=[]
    for a,b,c in words:
        W=max(0,a+b+c-1)
        if case=='point':
            f=[a-L,U-a,b-L,U-b]
            wc=roof-W
        else:
            f=[2*e+a-c,2*e+c-a,2*e+b-c,2*e+c-b]
            wc=3*low**2-lower_h+Q(5,4)*(c-low)+Q(9,4)*e-W
        feature.append(f+[cap-int((a,b,c)==z) for z in ((0,1,1),(1,0,1),(1,1,0))]+[wc])
    den=lcm(*(val.denominator for row in feature for val in row))
    return top,tuple(sorted({L,U})),[[int(v*den) for v in row] for row in feature]


def masses(w,t,v,y):
    c1=(y-w*t)/(1-w)
    q=(1-t-c1+v,c1-v,t-v,v)
    assert sum(q)==1 and w*t+(1-w)*c1==y
    return [z*(1-w)*f for z in (w,1-w) for f in q]


def evaluations(m,score):
    result=[]
    for b in bits:
        base=0
        diff=[]
        for k,c in enumerate(bits):
            off=sum(m[4*i+k]*score[2*b[i]+c[i]] for i in (0,1))
            on=sum(m[4*i+k]*score[4+2*b[i]+c[i]] for i in (0,1))
            base+=off; diff.append(on-off)
        vals=[base]
        for d in diff:
            vals=vals+[v+d for v in vals]
        result.extend(vals)
    return result


def signs(weights,interval,tri,ys,features):
    assert len(weights)==48 and all(type(w) is int and w>=0 for w in weights)
    ctrl=[[sum(weights[8*k+j]*row[j] for j in range(8)) for row in features] for k in range(6)]
    nodes=((0,0),(1,1),(2,2),*pairs)
    for y in ys:
        all_masses=[]; all_scores=[]
        for i in range(4):
            w=((3-i)*interval[0]+i*interval[1])/3
            for j,k in nodes:
                t,v=((tri[j][a]+tri[k][a])/2 for a in (0,1))
                all_masses.append(masses(w,t,v,y))
                all_scores.append([(3-i)*(ctrl[j][a]+ctrl[k][a])+i*(ctrl[j+3][a]+ctrl[k+3][a]) for a in range(8)])
        den=lcm(*(v.denominator for row in all_masses for v in row))
        values=[evaluations([int(v*den) for v in row],score) for row,score in zip(all_masses,all_scores)]
        for mode in range(64):
            for k,(j,l) in enumerate(nodes):
                nodal=[]
                for i in range(0,24,6):
                    f=values[i+k][mode]
                    nodal.append(2*f if j==l else 4*f-values[i+j][mode]-values[i+l][mode])
                a,b,c,d=nodal
                X=27*b-8*a-d
                Y=27*c-a-8*d
                assert max(a,d,2*X-Y,2*Y-X)<0


def check(case,data):
    nu,e=Q(data.NU),Q(data.ERROR)
    top,ys,ft=parameters(case,nu,e)
    tree=json.loads(zlib.decompress(b85decode(data.DATA)))
    stack=[((Q(0),Q(1,2)),((Q(0),Q(0)),(top,Q(0)),(top,top)),0)]
    count=depth=0
    for token in tree:
        wr,tri,level=stack.pop()
        if isinstance(token,list):
            signs(token,wr,tri,ys,ft)
            count+=1;depth=max(depth,level)
        elif token==0:
            mid=sum(wr)/2
            stack.extend((((wr[0],mid),tri,level+1),((mid,wr[1]),tri,level+1)))
        else:
            assert token in (1,2,3)
            i,j=pairs[token-1]; k=3-i-j
            m=tuple((a+b)/2 for a,b in zip(tri[i],tri[j]))
            stack.extend(((wr,(tri[i],m,tri[k]),level+1),(wr,(m,tri[j],tri[k]),level+1)))
    assert not stack and len(tree)==2*count-1
    print(case,'nu',nu,'TV',e,'leaves',count,'depth',depth,'strict controls',count*len(ys)*24*64)


def signed_replay():
    # Take only the certified atom weights from the witness. Rebuild the hidden response
    # tables and the reference law in independent conventions, including the interference sign.
    from round30_witness import model,labels,w,t,q
    _,p,h=model()
    nu=h/(2*Q(25800,56641)**3)
    N=[Q(0)]*8
    for mass,code in zip(p,labels):
        for i,pr in enumerate((w,1-w)):
            for j,pj in enumerate(q):
                b=(code//16 >> (1-i))&1
                c=(j >> (1-i))&1
                a=(code >> j)&1
                N[4*a+2*b+c]+=mass*pr*pj
    pos=[1-3*r0/2,0,0,r0/2,0,r0/2,r0/2,0]
    cell_count=0
    for outcomes in product(range(4),repeat=3):
        ordinary=Q(0)
        amplitudes=[]
        n_fine=sum(o in (1,2) for o in outcomes)
        for route in words:
            amp=1; prob=Q(1)
            for i,o in enumerate(outcomes):
                left,right=1-route[i-1],route[i]
                bra=((1,0,0,0),(0,200,129,0),(0,129,-200,0),(0,0,0,1))[o]
                amp*=bra[2*left+right]
                if o in (0,3):
                    prob*=int(left+right==(0 if o==0 else 2))
                elif left+right!=1:
                    prob=Q(0)
                elif n_fine==1:
                    prob*=1-r0 if (o==1)==bool(right) else r0
            amplitudes.append(amp)
            if n_fine==3 and prob:
                bits_=tuple(int(o==2) for o in outcomes)
                idx=4*bits_[0]+2*bits_[1]+bits_[2]
                prob*=pos[idx] if route==(1,1,1) else N[7-idx]
            ordinary+=prob/8
        born=((1-nu)*sum(a*a for a in amplitudes)+nu*sum(amplitudes)**2)/(8*56641**n_fine)
        assert ordinary==born
        cell_count+=1
    print('signed-amplitude replay',cell_count,'visibility',nu)


if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('case',nargs='?',choices=('all','point','strip','witness'),default='all')
    case=args.parse_args().case
    if case in ('all','witness'): signed_replay()
    if case in ('all','point'):
        import round30_point_data
        check('point',round30_point_data)
    if case in ('all','strip'):
        import round30_strip_data
        check('strip',round30_strip_data)
