"""Independent Bernstein replay in tangent and visibility coordinates."""
from fractions import Fraction as Q
from math import comb


def inverse_grid(degree):
    # Invert evaluation of the Bernstein basis on the equally spaced grid.
    rows=[]
    for i in range(degree+1):
        x=Q(i,degree)
        rows.append([comb(degree,j)*x**j*(1-x)**(degree-j) for j in range(degree+1)]
                    +[int(i==j) for j in range(degree+1)])
    for j in range(degree+1):
        v=rows[j][j]
        assert v
        rows[j]=[x/v for x in rows[j]]
        for i in range(degree+1):
            if i!=j:
                v=rows[i][j]
                rows[i]=[x-v*y for x,y in zip(rows[i],rows[j])]
    return [r[degree+1:] for r in rows]


def polynomials(k,v):
    d=1+k*k
    r=k*k/d
    h=2*v*k**3/d**3
    s=r*(1-r)-h
    H=3*r*r-h
    e=Q(1,88)
    b=r-e
    a=(H+s)/2+e
    p4=2*(r**3-r*H+(H**2-s**2)/4+(1-2*r)*(H-2*s)**2/(4*r))
    tv=(h-2*r*r-(2-r+e)*e)*(b-a)+a*(b*b-a)
    # Every returned expression is polynomial, degrees at most (14,2).
    return (s*d**3,(H-2*s)*d**3,(2*r*k*k-H)*d**3,
            (p4-Q(1,85))*d**6*k*k,(b*b-a)*d**3,tv*d**6)


def main():
    lo,hi=Q(6449,10000),Q(65154,100000)
    assert lo**2/(1+lo**2)<Q(47,160)<Q(149,500)<hi**2/(1+hi**2)
    nk,nv=14,2
    ik,iv=inverse_grid(nk),inverse_grid(nv)
    vals=[[polynomials(lo+(hi-lo)*i/nk,Q(999,1000)+Q(j,1000*nv))
           for j in range(nv+1)] for i in range(nk+1)]
    for quantity in range(len(vals[0][0])):
        along_k = [[sum(ik[i][n]*vals[n][j][quantity] for n in range(nk+1))
                    for j in range(nv+1)] for i in range(nk+1)]
        coeffs=[sum(iv[j][n]*row[n] for n in range(nv+1))
                for row in along_k for j in range(nv+1)]
        assert min(coeffs)>0
    print("270 strictly positive Bernstein coefficients on one enclosing rectangle")


if __name__=="__main__":
    main()
