"""Rational bounds for the unlimited-source claims of Round 29."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt


def root_lower(q):
    scale = 10**32
    root = isqrt((q.numerator*scale**2)//q.denominator)
    return Q(root,scale)


def strip():
    a,b = Q(47,160),Q(149,500)
    e = Q(1,88)
    lows = []
    for i in range(512):
        l = a+(b-a)*i/512
        u = a+(b-a)*(i+1)/512
        t,T = l*(1-l),u*(1-u)
        hmin = 2*Q(999,1000)*t*root_lower(t)
        hmax = 2*T*(root_lower(T)+Q(1,10**32))
        h0,h1 = 3*l*l-hmax,3*u*u-hmin
        s0,s1 = t-hmax,T-hmin
        assert 0<s0<=s1 and h0>2*s1
        # Negative derivative of the scalar P4 bound in the pair sum.
        assert -l+h1/2+(1-2*l)*h1/(2*l)<0
        p4 = 2*(l**3-u*h1+(h0**2-s1**2)/4+
                (1-2*u)*(h0-2*s1)**2/(4*u))
        # Use opposite visibility endpoints coherently for the P4 bound
        # if an interval spanning the full visibility strip is too wide.
        if p4<=Q(1,85):
            for j in range(16):
                hl = 2*(Q(999,1000)+Q(j,16000))*t*root_lower(t)
                hu = 2*(Q(999,1000)+Q(j+1,16000))*T*(root_lower(T)+Q(1,10**32))
                Hlo,Hhi = 3*l*l-hu,3*u*u-hl
                shi=T-hl
                assert Hlo>2*shi>0
                assert 2*(l**3-u*Hhi+(Hlo**2-shi**2)/4+
                          (1-2*u)*(Hlo-2*shi)**2/(4*u))>Q(1,85)
        U = ((h1+s1)/2+e)/(l-e)
        assert 0<U<l-e and u+e<Q(1,2)
        gap = hmin-2*u*u+(l-e)*U*(l-e-U)/(1-U)-(2-l+e)*e
        assert gap>0
        lows.append(gap)
    print("512 closed r cells, rational P4 and TV signs; TV margin >",int(min(lows)*10**7),"/ 10^7")


def point():
    r=Q(16641,56641)
    h=2*Q(129*200,56641)**3
    s,H=r*(1-r)-h,3*r*r-h
    bound=2*(r**3-r*H+(H**2-s**2)/4+(1-2*r)*(H-2*s)**2/(4*r))
    assert bound==Q(418202567414619418971444636,33020639013933681073473363841)>Q(1,80)
    print("referee-point lower bound",bound)


def test_moment_inequality():
    # Direct exhaustive evaluation, including chance responses.
    p=(Q(2,5),Q(3,5))
    q=(Q(1,4),Q(3,4))
    z=(Q(2,3),Q(1,3))
    for seed in range(1,21):
        f=lambda i,j: Q((seed*(i+1)+3*j)%9,12)
        b=lambda i,k: Q((2*seed+i+2*k)%7,7)
        c=lambda j,k: Q((seed+2*j+k)%6,6)
        spread=0
        for i,I,j,J in product(range(2),repeat=4):
            a=(f(i,j),f(i,J),f(I,j),f(I,J))
            for bit in range(4):
                v=p[i]*p[I]*q[j]*q[J]
                for k in range(4):
                    v*=a[k] if k==bit else 1-a[k]
                spread+=v
        mu=sum(p[i]*q[j]*f(i,j) for i,j in product(range(2),repeat=2))
        bs=sum(p[i]*z[k]*b(i,k) for i,k in product(range(2),repeat=2))
        cs=sum(q[j]*z[k]*c(j,k) for j,k in product(range(2),repeat=2))
        ab=ac=n=0
        for i,j,k in product(range(2),repeat=3):
            weight=p[i]*q[j]*z[k]*f(i,j)
            ab+=weight*b(i,k)
            ac+=weight*c(j,k)
            n+=weight*b(i,k)*c(j,k)
        if 0<mu<=Q(1,2):
            assert spread>=2*(mu*bs*cs-ab*cs-ac*bs+ab*ac+(1-2*mu)*n*n/mu)
    print("20 rational sampled response triples exercised")


if __name__=="__main__":
    strip()
    point()
    test_moment_inequality()
