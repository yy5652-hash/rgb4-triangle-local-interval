"""Independent direct 150-triple stochastic model and coherent Born replay, at 90 digits."""
from decimal import Decimal as D, localcontext
from itertools import product

def check(r):
    u=(1-r).sqrt();v=r.sqrt()
    a=D('.45857')+(r-D('.29375'))*D('1.6')
    b=(r/a-a)/2;c=1-a-b
    # Recover third-source weights and local response probabilities from linear moment equations.
    pair=2*r*r-r/2; trip=3*r*r-3*r/2+2*(u*v)**3
    w=trip/(a*(a+2*b))
    z=(pair-w*(1-c)**2)/c**2
    s=(1-w-z)/2
    pM=(pair-w*r)/(s*a*b)
    pL=((r-z*c-w*(1-c))/s-b*pM)/c
    x=(1-(1-2*r).sqrt())/2
    weights=[[1-x,x,a,b,c],[1-x,x,a,b,c],[1-x,x,s,s,z,w]]
    flags=[[0,0,1,1,1],[0,0,1,1,1],[0,0,1,1,1,1]]
    # Party i reads source i-1 and source i. Party 1 is the ternary anchor.
    masks=((0,pM,pL),(0,0,0),(0,0,1),(1,1,0))
    mass=dict.fromkeys(product(range(4),repeat=3),D(0))
    for marks in product(*(range(len(law)) for law in weights)):
        pw=D(1)/8
        for j,k in enumerate(marks):pw*=weights[j][k]
        laws=[]
        for j in range(3):
            l,h=marks[j-1],marks[j]
            g,f=flags[j-1][l],flags[j][h]
            if f!=g:laws.append(((3*g,1),));continue
            if not f:p=int(l!=h)
            elif j==1:p=int((l-2,h-2) in ((0,0),(1,0),(0,1)))
            elif j==0:p=masks[l-2][h-2]
            else:p=masks[(1,0,2,3)[h-2]][l-2]
            rare=2-f;laws.append(((rare,p),(3-rare,1-p)))
        for outcome in product(*laws):
            val=pw
            for _,prob in outcome:val*=prob
            mass[tuple(o for o,_ in outcome)]+=val
    error=D(0)
    # Trace of 2x2 local amplitude matrices, including the Bell anticorrelation.
    matrices=(((0,1),(0,0)),((u,0),(0,v)),((v,0),(0,-u)),((0,0),(1,0)))
    for outs,p in mass.items():
        A,B,C=(matrices[i] for i in outs)
        amp=sum(A[i][j]*B[j][k]*C[k][i] for i,j,k in product(range(2),repeat=3))
        error=max(error,abs(p-amp**2/D(8)))
    assert error<D('1e-85')
    print(f'r={r}: 150 triples, 64/64 masses, max error {error:.1E}')
if __name__=='__main__':
    with localcontext() as ctx:
        ctx.prec=90
        for x in ('.29375','.2937585','.29375901'):check(D(x))
