"""Rational Bernstein certificate for the unrestricted endpoint transport."""
from fractions import Fraction as F
from math import comb


LEFT, RIGHT = F(1015453,1562500), F(64989,100000)
WITNESSES = ((274455,530269901754,78952495245), (25962,431565602316,108143898066))


def parameters(z):
    d = 1+z*z
    r, h = z*z/d, z/d
    return r, h*h-2*h**3, 3*r*r-2*h**3, 2*h**3/200000000


def rows(z):
    r,q,t,noise = parameters(z)
    R,Q,T,_ = parameters(RIGHT)
    lam = (1-R)*(1+z*z)
    eta = 1-lam
    scores = []
    denominator = (1+z*z)**3
    for k_low,k_high in ((0,F(3,50)), (F(3,50),t+noise)):
        c = lam**2*(q+noise)+lam*eta*(2*r-k_low)+lam*eta**2*(1-3*r+k_low)-Q
        b = 3*R-1+lam**3*(1-3*r+k_high)-T
        for margin, cap, budget in WITNESSES:
            for cost in (0,cap*c,budget*b,cap*c+budget*b):
                scores.append((margin-cost)*denominator)
    return scores


def bernstein(values):
    n = len(values)-1
    # Newton forward interpolation at nodes j/n, then monomials to Bernstein.
    power = [F(0)]*(n+1)
    basis = [F(1)]
    while values:
        for i,coefficient in enumerate(basis):
            power[i] += coefficient*values[0]
        k = len(basis)-1
        nxt = [F(0)]*(k+2)
        for i,coefficient in enumerate(basis):
            nxt[i] -= coefficient*k/(k+1)
            nxt[i+1] += coefficient*n/(k+1)
        basis = nxt
        values = [b-a for a,b in zip(values,values[1:])]
    return [sum(power[j]*F(comb(i,j),comb(n,j)) for j in range(i+1))
            for i in range(n+1)]


if __name__ == "__main__":
    n = 12
    grid = [rows(LEFT+(RIGHT-LEFT)*F(j,n)) for j in range(n+1)]
    controls = [bernstein(list(line)) for line in zip(*grid)]
    assert min(min(line) for line in controls) > 2000
    # Off-grid evaluation also checks the interpolation convention.
    point = F(5,17)
    basis = [comb(n,j)*point**j*(1-point)**(n-j) for j in range(n+1)]
    assert [sum(a*b for a,b in zip(basis,line)) for line in controls] == rows(LEFT+(RIGHT-LEFT)*point)
    print(len(controls)*(n+1), "positive rational Bernstein controls; minimum >", 2000)
    print("new r endpoint",parameters(LEFT)[0],"gain",float(parameters(RIGHT)[0]-parameters(LEFT)[0]))
