"""Independent rational transport check and high-precision full-network replay."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import permutations, product


def transport():
    start, stop = F(64988992,10**8), F(64989,10**5)
    def data(z):
        r = 1-1/(1+z*z)
        h = z/(1+z*z)
        return r, r*(1-r)*(1-2*h), 3*r*r-2*h**3, h**3/10**8

    R,Q,T,_ = data(stop)
    worst = 1000000
    for j in range(256):
        rl,ql,_,_ = data(start+(stop-start)*j/256)
        rh,_,th,noise = data(start+(stop-start)*(j+1)/256)
        lhi = (1-R)/(1-rh)
        ehi = (R-rl)/(1-rl)
        # q decreases, while T and h increase here. Each retained factor
        # is nonnegative, so separate upper endpoints are safe.
        for kl,ku in ((0,F(6,100)),(F(6,100),th+noise)):
            c = lhi**2*(ql+noise)+lhi*ehi*(2*rh-kl)+lhi*ehi**2*(1-3*rl+kl)-Q
            b = 3*R-1+lhi**3*(1-3*rl+ku)-T
            for m,C,J in ((25962,431565602316,108143898066),(274455,530269901754,78952495245)):
                worst = min(worst,m-C*max(0,c)-J*max(0,b))
    assert worst > 750
    print("1024 rational branch/split bounds; minimum unscaled margin >", int(worst))


def raw_model(r,x):
    s = 2*r*r-r/2
    y = (r/x-x)/2
    w = 1-x-y
    a = (r-s-w*(1-w))/(1-x-2*w+2*w*w)
    c = (r-w-a*(1-x-2*w))/(1-2*w)
    return a*x*y+c*r-s, (x,y,w), (a,a,1-2*a-c,c)


def state_laws(r):
    left,right = D(".45"),D(".47")
    side = raw_model(r,left)[0]>0
    assert (raw_model(r,right)[0]>0) != side
    for _ in range(320):
        mid = (left+right)/2
        if (raw_model(r,mid)[0]>0)==side:
            left=mid
        else:
            right=mid
    _,p,z = raw_model(r,(left+right)/2)
    return p,z


def kernel(a,b,c,d):
    if a==b==0:
        return D(c==0)
    if a==b==1:
        return D(c==3)
    u,v = d
    return ((D(0),v,-u,D(0)) if a else (D(0),u,v,D(0)))[c]


def born_tables(r):
    uv = ((1-r).sqrt(),r.sqrt())
    diagonal,coherent = {},{}
    for outcome in product(range(4),repeat=3):
        amplitudes = []
        for f in product(range(2),repeat=3):
            amp = D(1)
            for i in range(3):
                amp *= kernel(f[i-1],1-f[i],outcome[i],uv)
            amplitudes.append(amp)
        diagonal[outcome] = sum(a*a for a in amplitudes)/8
        coherent[outcome] = sum(amplitudes)**2/8
    return diagonal,coherent


def ordinary(r,p,z,retain):
    # Edge order is AB (Y), BC (selector), CA (X). Each source sends one
    # token with an independent fair direction and then a conditional payload.
    small = (1-(1-2*r).sqrt())/2
    def source(weights):
        return [(0,0,(1-small)/2),(0,1,small/2)]+[(1,j,w/2) for j,w in enumerate(weights)]
    law = dict.fromkeys(product(range(4),repeat=3),D(0))
    for Y,Z,X in product(source(p),source(z),source(p)):
        ix,iy,iz = X[1],Y[1],Z[1]
        payload = [ix+iy<=1, False, False]
        if Z[0]:
            payload[1] = bool((3,0,1,6)[iz] & (4>>iy))
            payload[2] = bool((0,3,1,6)[iz] & (4>>ix))
        options = []
        for station,(prev,cur) in enumerate(((X,Y),(Y,Z),(Z,X))):
            count = prev[0]+1-cur[0]
            if count!=1:
                options.append([(0 if count==0 else 3,D(1))])
                continue
            rare = D(payload[station] if cur[0] else prev[1]!=cur[1])
            if station<2:
                rare = retain*rare+(1-retain)*r
            chi0 = rare if cur[0] else 1-rare
            options.append([(1,chi0),(2,1-chi0)])
        for a,b,c in product(*options):
            law[a[0],b[0],c[0]] += X[2]*Y[2]*Z[2]*a[1]*b[1]*c[1]
    return law


def det4(matrix):
    total = D(0)
    for perm in permutations(range(4)):
        sign = (-1)**sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
        total += sign*matrix[0][perm[0]]*matrix[1][perm[1]]*matrix[2][perm[2]]*matrix[3][perm[3]]
    return total


def exact_support_check(p,z):
    rows = {}
    for a,b in product(range(8),range(16)):
        cells = [D(0)]*8
        for i,j in product(range(3),range(4)):
            av = (a>>(2-i))&1
            bv = (b>>(3-j))&1
            cv = ((0,3,1,6)[j]>>(2-i))&1
            cells[4*av+2*bv+cv] += p[i]*z[j]
        score = 177*cells[3]+77*cells[5]+176*cells[6]+570*(cells[3]+cells[5]+cells[6]+2*cells[7])
        rows[16*a+b] = [D(1),sum(cells[4:]),cells[2]+cells[3]+cells[6]+cells[7],score]
    base = [rows[i] for i in (10,73,97)]
    determinants = [det4(base+[row]) for row in rows.values()]
    assert all(abs(determinants[i])<D("1e-85") for i in (10,73,97))
    assert all(v < -D(".2") for i,v in enumerate(determinants) if i not in (10,73,97))


def uniform_face_audit(hulls):
    # Only the list of enclosing boxes is shared. Form the score directly
    # from the 12 hidden triples and audit its centered monomial coefficients.
    masks = []
    for a,b in product(range(8),range(16)):
        cells = []
        for i,j in product(range(3),range(4)):
            av,bv,cv = a>>(2-i)&1,b>>(3-j)&1,(0,3,1,6)[j]>>(2-i)&1
            cells.append((av,bv,(0,0,0,747,0,647,746,1140)[4*av+2*bv+cv]))
        masks.append(cells)

    def values(coords):
        x,y,a,c = coords
        unit = 2*10**6
        masses = [i*j for i,j in product((x,y,unit-x-y),(a,a,unit-2*a-c,c))]
        rows = [tuple(sum(w*bits[col] for w,bits in zip(masses,mask))
                      for col in range(3)) for mask in masks]
        vec = [tuple(x-y for x,y in zip(row,rows[10])) for row in rows]
        p,q,h = vec[73]
        s,t,k = vec[97]
        return [q*s-p*t]+[
                -(p*(t*w-k*v)-q*(s*w-k*u)+h*(s*v-t*u))
                for i,(u,v,w) in enumerate(vec) if i not in (10,73,97)]

    indices = list(product(range(3),repeat=4))
    count = 0
    for bounds in hulls:
        nodes = [(2*l,l+h,2*h) for l,h in bounds]
        grid = {idx:values([nodes[i][k] for i,k in enumerate(idx)]) for idx in indices}
        for axis in range(4):
            prev = grid
            grid = {}
            for idx in indices:
                left,mid,right = [prev[idx[:axis]+(j,)+idx[axis+1:]] for j in range(3)]
                if idx[axis]==0:
                    grid[idx] = [2*m for m in mid]
                elif idx[axis]==1:
                    grid[idx] = [h-l for l,h in zip(left,right)]
                else:
                    grid[idx] = [l+h-2*m for l,m,h in zip(left,mid,right)]
        constant = grid.pop((0,0,0,0))
        assert all(c>sum(abs(v) for v in tail) for c,tail in zip(constant,zip(*grid.values())))
        count += len(constant)
    print(count, "uniform centered power-series bounds on the supplied boxes")


if __name__=="__main__":
    transport()
    getcontext().prec = 105
    r = D(16641)/56641
    p,z = state_laws(r)
    exact_support_check(p,z)
    diagonal,coherent = born_tables(r)
    for keep in (D(1),D(".6"),D(0)):
        table = ordinary(r,p,z,keep)
        j = (1,1,1)
        visibility = (table[j]-diagonal[j])/(coherent[j]-diagonal[j])
        err = max(abs(table[k]-(diagonal[k]+visibility*(coherent[k]-diagonal[k]))) for k in table)
        assert err < D("1e-90") and abs(sum(table.values())-1)<D("1e-90")
        if keep==1:
            assert D(".999898333393252867797635280520800338711044872185175629913514")<visibility
            assert visibility<D(".999898333393252867797635280520800338711044872185175629913515")
        if keep==0:
            assert abs(visibility)<D("1e-98")
        print("retain",keep,"visibility",f"{visibility:.60f}","64-cell max error",f"{err:.2E}")
    from round20_visibility import uniform_slab
    uniform_face_audit(uniform_slab()[3])
