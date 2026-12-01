"""Independent 90-digit ordered-output replay of the small locality extension."""
from decimal import Decimal as D, getcontext
from itertools import product

getcontext().prec = 90
ZERO, ONE = D(0), D(1)


def check(r):
    u, v = (1-r).sqrt(), r.sqrt()
    a = D(917)/2000
    b = (r/a-a)/2
    c = 1-a-b
    m = r*(2*r-D('0.5'))
    triple = 3*m-3*r*r+2*(u*v)**3
    w = triple/r
    y = (m-triple)/(a*b)
    z = (m-w*(1-c)**2)/c**2
    x = (r-(1-a)*y-(1-c)*w)/c-z
    t = 1-2*(x+y)-z-w
    z_states = [(4,0,x),(0,4,x),(6,0,y),(0,6,y),(4,4,z),(3,3,w),(0,0,t)]
    if min(a,b,c,x,y,z,w,t) <= 0:
        raise ValueError("negative weight")
    p = (1-(1-2*r).sqrt())/2
    zero = [(0,0,(1-p)/2),(0,1,p/2)]
    xy = zero + [(1,i,weight/2) for i,weight in enumerate((a,b,c))]
    zz = zero + [(1,(l,k),mass/2) for l,k,mass in z_states]
    law = {out: ZERO for out in product(range(4), repeat=3)}
    for xx, yy, zz_mark in product(xy,xy,zz):
        cycle = (xx,yy,zz_mark)
        outputs = []
        for i in range(3):
            left, right = cycle[i], cycle[(i+1)%3]
            if left[0] != right[0]:
                outputs.append(3*left[0])
            elif left[0] == 0:
                rare = left[1] != right[1]
                outputs.append(1+int(rare))
            else:
                if i==0:
                    rare = xx[1]+yy[1] <= 1
                elif i==1:
                    rare = (zz_mark[1][1] >> yy[1]) & 1
                else:
                    rare = (zz_mark[1][0] >> xx[1]) & 1
                outputs.append(2-int(rare))
        law[tuple(outputs)] += xx[2]*yy[2]*zz_mark[2]

    # Direct coherent Bell-history sum. Basis order at each site: 00,01,10,11.
    bras = ((ONE,ZERO,ZERO,ZERO),(ZERO,u,v,ZERO),
            (ZERO,v,-u,ZERO),(ZERO,ZERO,ZERO,ONE))
    error = ZERO
    for out, mass in law.items():
        amp = ZERO
        for bits in product((0,1),repeat=3):
            term = ONE
            for j in range(3):
                basis = 2*bits[j]+1-bits[(j+1)%3]
                term *= bras[out[j]][basis]
            amp += term
        error = max(error,abs(amp*amp/8-mass))
    if error > D('1e-80'):
        raise ValueError((r,error))
    print(f'r={r} 64/64 max absolute error {error}')


if __name__ == '__main__':
    for r in map(D, ('0.293750','0.293754','0.293758')):
        check(r)
