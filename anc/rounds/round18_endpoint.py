"""Exact RGB4 pointwise branch scores and robust bounds from Round 17 weights."""
from collections import Counter
from fractions import Fraction as Q
from math import lcm
import sys

from round17_slabs import SLABS


def geometry(witness, tight, independent):
    if independent:
        from round14_interval import coefficients as counter, orbits
        sizes = [len(orbit) for orbit in orbits()]
    else:
        from round14_replay import atom_scores as counter, SIZES
        sizes = SIZES
    eq, pos, gram, branch = (Counter() for _ in range(4))
    for (tag, key), weight in witness:
        assert isinstance(weight, int) and (weight >= 0 or tag == 'sym')
        if tag == 'sym':
            eq[key] += weight
        elif tag in ('meanlo', 'meanhi'):
            eq[key] += weight if tag == 'meanlo' else -weight
        elif tag == 'gram':
            gram[key] += weight
        elif tag == 'cap':
            pos[key] += weight
        else:
            assert tag == ('sumhi' if tight else 'sumlo') and 0 <= key < 32
            for code in (3, 5, 6):
                branch['cap', code, key] += weight
            branch['budget', key] += weight
    base = counter((eq.items(), pos.items(), gram.items()))
    change = counter(([], branch.items(), []))
    sign = -1 if tight else 1
    rows = []
    for (a,r,q,t),(b,_,c,d) in zip(base, change, strict=True):
        assert c == 3*d
        # The polynomial score is A+B*r+C*q+D*T+E*(L-s), L=T+3q.
        rows.append((a+sign*b,r,q,t,sign*d))
    # The ordinary rows are scaled by 10^6. Conditioning on the named
    # permutation and a disjoint flag bounds each block by its max flag weight.
    mu = sum(max((abs(w) for k,w in eq.items() if k[0:2]==('mean',root)), default=0)
             for root in range(2))
    cap = max(sum(pos['cap',i,f] for i in (3,5,6)) for f in range(32))
    budget = max(pos['budget',f] for f in range(32))
    return rows, sizes, (mu,cap,budget)


def values(z):
    d = 1+z*z
    r,h = z*z/d,z/d
    q,t = h*h*(1-2*h),3*r*r-2*h**3
    return r,q,t,t+3*q


def controls(lo,hi,eps):
    # D^3 times 1,r,q,T,L-eps, where D=1+z^2.
    from round14_interval import basis
    mat,den=basis(lo,hi)
    return [tuple(Q(x,den) for x in row) + (Q(row[3]+3*row[2],den)-eps*Q(row[0],den),)
            for row in mat]


LOW, HIGH, THRESHOLD = Q('0.64989'), Q('0.6499'), Q('0.00035')


def corrected(witness, additions):
    extra=[]
    for key,n in additions:
        if key[0]=='sym':
            extra.append((('sym',key),n))
        else:
            assert key[0]=='mean'
            extra.append((('meanlo' if n>0 else 'meanhi',key),abs(n)))
    return witness+extra


def paired_controls(independent):
    if independent:
        # Independent eight-node evaluation and Bernstein matrix elimination.
        from round14_replay import collocation
        for row in collocation(LOW,HIGH):
            def extend(chunk):
                one,r,q,t=chunk
                return [one,r,q,t,t+3*q-THRESHOLD*one]
            yield extend(row[:4]),extend(row[4:])
    else:
        matrix=controls(LOW,HIGH,THRESHOLD)
        for k in range(8):
            yield ([(7-k)*x for x in matrix[min(k,6)]],
                   [k*x for x in matrix[max(k-1,0)]])


def verify(independent=False):
    from round18_endpoint_weights import CORRECTIONS
    for tight,w in enumerate(SLABS[0][3]):
        left,right=[geometry(corrected(w,c[tight]),tight,independent) for c in CORRECTIONS]
        rows0,sizes,n0=left
        rows1,sizes1,n1=right
        assert sizes==sizes1 and len(sizes)==1897 and sum(sizes)==65536
        # Linear interpolation of admissible scores with nonnegative weights.
        # For D=1+z^2 the physical normalized orbit score is bounded by the
        # largest control ratio of its degree-seven numerator and D^3.
        worst=None
        for a,b in paired_controls(independent):
            den=lcm(*(x.denominator for x in a+b))
            ia=[int(x*den) for x in a]
            ib=[int(x*den) for x in b]
            base=ia[0]+ib[0]
            assert base>0
            for size,row0,row1 in zip(sizes,rows0,rows1,strict=True):
                val=sum(x*y for x,y in zip(ia,row0))+sum(x*y for x,y in zip(ib,row1))
                v=Q(val,size*base*10**6)
                if worst is None or v>worst:
                    worst=v
        assert worst<0,(tight,worst)
        norm=tuple(map(max,zip(n0,n1)))
        mu,cap,budget=norm
        uniform=-worst/(mu+cap+budget)
        distance=-worst/(mu+cap+2*budget)
        assert uniform>Q(2,10**8) and distance>Q(18,10**9)
        assert worst < -(25962 if tight else 274455)
        assert cap >= 3*budget
        # A calibrated sector has mean error zero and cost Psi >= (3*c+b)/2.
        # The optimal fair full-law TV is inf(Psi)/8; repair costs at most 50.
        full_radius = -3*worst/(800*cap)
        assert full_radius > Q(225,10**12)
        print("tight" if tight else "loose","worst",worst,"norm",norm,flush=True)
        print("uniform input tolerance",uniform,"eight-cell TV tolerance",distance,flush=True)
    print("strict signs",8*1897*2,"on",LOW,HIGH,flush=True)


if __name__=='__main__':
    verify('--independent' in sys.argv)
