"""Exact corner certificate for every matched positive-direction table."""
from fractions import Fraction as F


def main():
    lo, hi, vis = F(47,160), F(149,500), F(999,1000)
    # L=r+2 nu sqrt(r(1-r)^3). The radical decreases on this interval.
    lmin, lmax = F(93,100), F(95,100)
    assert 4*vis**2*hi*(1-hi)**3 > (lmin-lo)**2
    assert 4*lo*(1-lo)**3 < (lmax-hi)**2
    assert lmin**2-hi > F(3,4)**2
    assert hi/lmin**2 < F(35,100) and lo > F(29,100)
    # Interpolation colors with heterogeneous rare means in [.29,.35].
    assert F(30,100)**2 > F(46,100)**2*F(42,100)
    assert F(42,100)**2 < F(30,100)
    bmax = F(27,100)
    assert (F(65,100)-bmax**2)**2 > F(71,100)*(2*bmax)**2
    # F_L in (0,r/2); along any fixed visibility F strictly decreases in r.
    assert 2*F(3,4)>lmax
    assert -F(3,2)*F(3,4)+2*lmax-4*lo+hi/2 < 0
    # Positive signs before squaring the two endpoint comparisons.
    c = F(1879,2000)
    assert c>hi and c*c>hi and c**3-2*hi*c+2*hi**2>0
    gap_l = 4*vis**2*hi*(1-hi)**3-(c-hi)**2
    gap_f = (c*c-hi)**3-(c**3-2*hi*c+2*hi**2)**2
    assert gap_l == F(373807841099,15625000000000000)>0
    assert gap_f == F(177258514689,1600000000000000)>0
    # L>r gives h>0; check the two automatic positive cells separately.
    hlow_squared = 4*vis**2*(lo*(1-lo))**3
    assert hlow_squared>hi**4 and 1-4*hi+3*lo**2>0
    print('PASS: color mass, derivative signs and two exact endpoint gaps')
    print('L corner square gap', gap_l, 'F comparison square gap', gap_f)


if __name__ == '__main__':
    main()
