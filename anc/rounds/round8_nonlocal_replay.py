"""Independent exact check via point evaluation and Bernstein collocation."""
from fractions import Fraction as F
from math import comb
from importlib import import_module
from round7_dual import REPS, SCALE, coefficients, dual_terms, graph_events


def sector_rows():
    rows=[]
    for events in graph_events():
        n=len(events)
        H=[[F(sum((a,b)==(i,j) for a,b,_,_ in events),n) for j in range(8)] for i in range(8)]
        rows.append((H,list(map(sum,H))))
    return rows


def evaluate(w,base,rows,t,l,h):
    standard,mult=w
    assert len(mult)==34 and min(mult)>=0
    old=coefficients(standard,base,t)
    q=(1-t**3)**2/(1+t*t)**3
    clip=[(l,h),(q-h,q-l)]
    out=[]
    for s,d in enumerate((7,0)):
        L,U=clip[s]
        weights=mult[s*17:(s+1)*17]
        cm=[U*b-L*a for a,b in zip(weights[:8],weights[8:16])]
        cm[d]+=(L+U)*weights[-1]
        ch=[a-b for a,b in zip(weights[:8],weights[8:16])]
        ch[d]-=weights[-1]
        const=-L*U*weights[-1]
        for k,(H,mu) in enumerate(rows):
            add=const+sum(x*y for x,y in zip(cm,mu))+sum(x*y for x,y in zip(ch,H[d]))
            out.append((old[s][k]+add/SCALE)*(1+t*t)**6)
    return out


def verify(names):
    rows=sector_rows()
    endpoint=0
    dom=None
    for name in names:
        cert=import_module(name)
        a,b,l,h=cert.DOMAIN
        assert l==endpoint and a<b and l<h
        dom=(a,b) if dom is None else (max(a,dom[0]),min(b,dom[1]))
        assert dom[0]<dom[1]
        endpoint=h
        w0,w1=cert.DATA
        base=[dual_terms(w[0]) for w in cert.DATA]
        degree=13
        mat=[]; vals=[]
        for k in range(degree+1):
            x=F(k,degree)
            t=a+(b-a)*x
            v0=evaluate(w0,base[0],rows,t,l,h)
            v1=evaluate(w1,base[1],rows,t,l,h)
            vals.append([(1-x)*p+x*q for p,q in zip(v0,v1)])
            mat.append([comb(degree,i)*x**i*(1-x)**(degree-i) for i in range(degree+1)])
        for k in range(degree+1):
            scale=mat[k][k]
            mat[k]=[x/scale for x in mat[k]]
            vals[k]=[x/scale for x in vals[k]]
            for i in range(degree+1):
                mult=mat[i][k]
                if i!=k and mult:
                    mat[i]=[x-mult*y for x,y in zip(mat[i],mat[k])]
                    vals[i]=[x-mult*y for x,y in zip(vals[i],vals[k])]
        n=len(REPS)
        worst=max(max(v[:n])+max(v[n:]) for v in vals)
        assert worst<0
        print('branch',l,h,'exact worst Bernstein coefficient',worst)
    assert endpoint==1


if __name__=='__main__':
    import sys
    verify(sys.argv[1:] or ['round8_nonlocal_'+s for s in ('small','middle','large')])
