"""Exercise the rank-one rounding argument on exact finite probability spaces."""
from fractions import Fraction as F
from itertools import product
from random import Random


def avg(values):
    v=list(values)
    return sum(v)/len(v)


def check(b,c,f,g,k):
    # b[j][s], c[i][s]. All three latent spaces are uniform.
    m=list(map(avg,b))
    n=list(map(avg,c))
    js=range(len(m))
    pairs=list(product(range(len(n)),js))
    h=[[avg(x*y for x,y in zip(b[j],c[i]))-m[j]*w for j in js] for i,w in enumerate(n)]
    err=[avg(abs(v-f[j]*g[i]) for j,v in enumerate(row)) for i,row in enumerate(h)]
    good=[0<w<1 and x<=k*min(w,1-w) for x,w in zip(err,n)]
    coordinates=[(g[i]/w,-g[i]/(1-w)) if good[i] else (F(0),F(0))
                 for i,w in enumerate(n)]
    ends=[min(0,*[min(z) for z in coordinates]),max(0,*[max(z) for z in coordinates])]
    def clip(x):
        return min(F(1),max(F(0),x))
    ideal=[[m[j]+d*f[j] for j in js] for d in ends]
    gates=[[clip(p) for p in row] for row in ideal]
    assert all(avg(abs(p-q) for p,q in zip(u,v))<=k for u,v in zip(ideal,gates))
    low,high=ends
    def mix(t):
        w=(t-low)/(high-low) if high>low else F(0)
        return [(1-w)*x+w*y for x,y in zip(*gates)]
    tv=F(0)
    output=[F(0)]*8
    for i,j in pairs:
        post1,post0=coordinates[i]
        source_prior=mix(0)[j]
        assert n[i]*mix(post1)[j]+(1-n[i])*mix(post0)[j]==source_prior
        for bit,p,z in [(0,1-n[i],post0),(1,n[i],post1)]:
            old=m[j]*p+(1 if bit else -1)*h[i][j]
            delta=old-p*mix(z)[j]
            tv+=abs(delta)/len(pairs)
            a=F((3*i+2*j)%7,7)
            for abit,w in ((0,1-a),(1,a)):
                for bbit,sign in ((0,-1),(1,1)):
                    output[4*abit+2*bbit+bit]+=sign*delta*w/len(pairs)
    assert sum(map(abs,output))/2<=tv<=k+2*avg(err)/k
    return (any(good),not all(good),ideal!=gates,tv,avg(err))


def check_clipping():
    # Two shared states have exactly separable covariance, including biased,
    # mixed, and constant responses at both other stations.
    b=[[F(1),F(0)],[F(1,3),F(2,3)],[F(1,5),F(1,5)]]
    c=[[F(1),F(0)],[F(2,3),F(1,9)],[F(1),F(1)]]
    f=[p-q for p,q in b]
    g=[(p-q)/4 for p,q in c]
    assert check(b,c,f,g,F(1,100))[3:]==(0,0)
    rng=Random(22)
    clipped=mixed=0
    for _ in range(120):
        b=[[F(rng.randrange(5),4) for _ in range(4)] for _ in range(5)]
        c=[[F(rng.randrange(5),4) for _ in range(4)] for _ in range(4)]
        f=[row[0]-avg(row) for row in b]
        g=[(row[0]-avg(row))*F(rng.choice((1,2,3)),2) for row in c]
        good,bad,clips,_,_=check(b,c,f,g,F(rng.choice((1,2,3)),5))
        clipped+=clips
        mixed+=good and bad
    assert clipped and mixed
    print('exact factor simulation; 120 rational perturbations;',clipped,'with clipping,',mixed,'mixed good/bad')


def referee_point():
    r=F(16641,56641)
    h=F(25800,56641)
    assert h*h==r*(1-r)
    s=2*r*r-r/2
    def residual(x):
        y=(r/x-x)/2
        w=1-x-y
        e=1-2*w
        a=(r-w-s+w*w)/(e-x+2*w*w)
        c=(r-w+(x-e)*a)/e
        return a*x*y+c*r-s
    xl,xu=F(45,100),F(47,100)
    direction=residual(xl)>0
    assert (residual(xu)>0)!=direction
    for _ in range(140):
        mid=(xl+xu)/2
        if (residual(mid)>0)==direction:
            xl=mid
        else:
            xu=mid
    assert residual(xl)*residual(xu)<0
    yl,yu=(r/xu-xu)/2,(r/xl-xl)/2
    wl,wu=1-xu-yu,1-xl-yl
    el,eu=1-2*wu,1-2*wl
    dl,du=el-xu+2*wl**2,eu-xl+2*wu**2
    assert min(xl,yl,wl,el,dl,xl-eu)>0
    al,au=(r-wu-s+wl**2)/du,(r-wl-s+wu**2)/dl
    assert al>0
    cl,cu=(r-wu+(xl-eu)*al)/eu,(r-wl+(xu-el)*au)/el
    assert cl>0 and 1-2*au-cu>0
    vl,vu=[(3*r*r-3*s+c*r)/(2*h**3) for c in (cl,cu)]
    assert F(99989,100000)<vl<=vu<F(9999,10000)
    print('referee point: exact root signs, positive template weights, 0.99989 < visibility < 0.99990')



def replica_score(b0,b1,c0,c1):
    """Input four rows of eight bits, with the same shared-copy order in all rows."""
    def minor(start):
        t=start+2
        bj=b0[start]-b0[start+1]
        bj_prime=b1[t]-b1[t+1]
        c_ij=(c0[start]-c0[start+1])*(c1[t]-c1[t+1])
        c_ji=(c1[start]-c1[start+1])*(c0[t]-c0[t+1])
        return bj*bj_prime*(c_ij-c_ji)
    return minor(0)*minor(4)


def check_replicas():
    # Independent uniform ternary selectors with two one-hot rows at each end.
    rows=((1,0,0),(0,1,0))
    cov=[[F(sum(x*y for x,y in zip(a,b)),3)-F(sum(a)*sum(b),9)
          for b in rows] for a in rows]
    det=cov[0][0]*cov[1][1]-cov[0][1]*cov[1][0]
    total=0
    for selectors in product(range(3),repeat=8):
        a,b=[[v[s] for s in selectors] for v in rows]
        total+=replica_score(a,b,a,b)
    assert F(total,3**8)==16*det**2==F(16,729)
    print('eight-copy integer score: 6561 ordered selectors; exact mean 16/729')


if __name__=='__main__':
    check_clipping()
    referee_point()
    check_replicas()
