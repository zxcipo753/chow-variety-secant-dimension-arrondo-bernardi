"""Deterministic proof checks for dimensions of sums of products.

Run with OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
No files, imports outside the standard library, or random system state are needed.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, gcd
from random import Random
from typing import NamedTuple

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def size(t, d):
    return comb(t + d - 1, t - 1)


def tangent(t, d):
    return d * (t - 1) + 1


def analytic_boundary(d):
    if d >= 6000:
        return 5
    w = 5
    while gcd(w, d) != 1 or size(w, d) < 50*d*d*w*(w+1)**2:
        w += 1
    return 4*w + 2


def exact_count(t, d, cap, nt):
    """Largest a <= cap with a*s_t + b*t = nt."""
    g = gcd(t, d-1)
    assert nt % g == 0
    modulus = t // g
    a = cap - (cap + (nt//g)*pow((d-1)//g, -1, modulus)) % modulus
    b, rem = divmod(nt - a*tangent(t, d), t)
    assert rem == 0
    return a, b


def fits(ambient, batches):
    """Successive uses of the room bound. Return False for an inconclusive test."""
    largest = 0
    for count, q in batches:
        if count < 0 or q < 1:
            return False
        if not count:
            continue
        room = ambient - (count-1)*q
        bound = (q-1)*max(largest, q) if largest else (q-1)*q//2
        largest = max(largest, q)
        if room <= bound:
            return False
        ambient = room-q
    return ambient >= 0


def step(t, d, nt, current, nxt, links=(0, 0), stage=0):
    """Certify one restriction to a known exact trace with ordinary or grouped data."""
    a, b = current
    u, v = nxt
    k, j = a-u, b+a-u-v
    p, q = links
    marked = 2*p+3*q
    loss = 4*p+11*q
    if min(a, b, u, v, k, j, b-j) < 0:
        return False
    if (stage == 1 and k < marked) or (stage == 2 and j < marked):
        return False
    H = nt*d//(t+d-1)
    st = tangent(t, d-1)
    tangents = [(k, st)]
    other = [(j, t)]
    if stage == 1:
        tangents = [(q, 3*st-11), (p, 2*st-4), (k-marked, st)]
    if stage == 2:
        other = [(q, 3*t), (p, 2*t), (j-marked, t)]
    e = a*tangent(t, d)+b*t-nt-(loss if stage == 1 else 0)
    assert u*tangent(t-1, d)+v*(t-1) == nt-H
    assert sum(c*s for c, s in tangents+other)+d*u+b-j == H+e
    return fits(H, tangents+other)


def root_check(n, d, nt, r, next_counts, after_counts):
    """One critical rank. Both residual stages with links are checked locally."""
    m = n-1
    s = tangent(n, d)
    H = nt*d//(m+d)
    M = nt-H
    E = r*s-nt
    L = (m-1)*(d-1)
    a = (M-m*r+L-1)//L
    # Rounding the loss may put a few dimensions of slack in the trace.
    excess = m*r+L*a-M
    for offset, free in ((0, False), (0, True), (-1, True), (1, False)):
        u = a+offset
        v = r-u
        for q in range(4 if not free and d >= 5 and n >= 6 else 1):
            ee = excess+L*offset-11*q
            p = 0 if free else max(0, (ee+(3 if E < 0 else 0))//4)
            e = ee-4*p
            marked = 2*p+3*q
            if not min(E, 0) <= e <= max(0, E) or u < marked or v < 0:
                continue
            if not fits(H, [(v, tangent(n, d-1)), (q, 3*d+11), (p, 2*d+4)]):
                continue
            assert v*tangent(n, d-1)+u*d+11*q+4*p == H+E-e
            fixed = (u, v)
            if not step(m, d, M, fixed, next_counts, (p, q), 1):
                continue
            if n == 5:
                if not marked:
                    return True
                if ternary(d, *next_counts, p):
                    return True
            elif step(m-1, d, M*(m-1)//(m+d-1), next_counts, after_counts, (p, q), 2):
                return True
    return False


def ternary(d, a, b, p):
    """An exact ternary endpoint. Count all traces, including every T on the cut."""
    if d < 100 or not (0 <= a <= 12 and 0 <= p <= d and b >= 2*p):
        return False
    assert a*tangent(3,d) + 3*b == size(3,d)
    unused = 0
    for e in range(d, d-10, -1):
        h = (e+2)//2 - a
        z = 1-e%2
        k = min(p, (h-2*z)//2)
        assert 0 <= k <= p and 2*z <= h-2*k <= b-2*p
        assert 2*(a+h)-z == e+1
        b -= h
        p -= k
        unused += h+z
        assert a*tangent(3,e-1) + 3*b + unused == size(3,e-1)
    assert p == 0
    room = size(3,d-10) - a*tangent(3,d-10)
    assert room-3*b == unused == 5*d-10-10*a
    assert unused > 2*tangent(3,d-10)
    return True


def finite_row(d):
    """Check a common descending sequence and splice in each root at its first two traces."""
    stop = analytic_boundary(d)
    N = [0, 1]
    for t in range(2, stop):
        N.append(N[-1]*(t+d-1)//(t-1))
    counts = [None]*stop
    ok = [False]*stop
    for t in range(3, stop):
        cap = N[t]//(t*d)
        if t == 3:
            cap = 12
        a, b = exact_count(t, d, cap, N[t])
        if min(a, b) >= 0 and t == 3 and ternary(d, a, b, 0):
            counts[t] = a, b
            ok[t] = True
        if t >= 4 and ok[t-1] and step(t, d, N[t], (a, b), counts[t-1]):
            counts[t] = a, b
            ok[t] = True
        if not ok[t] and t >= (6 if d == 4 else 3) and N[t] % t == 0:
            counts[t] = 0, N[t]//t
            ok[t] = True
        if t >= 4 and ok[t-1] and (not ok[t] or counts[t][0] == 0):
            # Seek the largest viable a. A smaller value can put more B on the trace.
            u, v = counts[t-1]
            room_cap = (N[t]-t*(u+v))//((t-1)*(d-1))
            a, b = exact_count(t, d, min(cap, room_cap), N[t])
            if a >= 0 and step(t, d, N[t], (a, b), counts[t-1]):
                counts[t] = a, b
                ok[t] = True
    missing = []
    for n in range(5, stop):
        s = tangent(n, d)
        ranks = sorted({N[n]//s, (N[n]+s-1)//s})
        if (not ok[n-2] or (n > 5 and not ok[n-3]) or
                not all(root_check(n, d, N[n], r, counts[n-2], counts[n-3]) for r in ranks)):
            missing.append(n)
    return missing


def tail_spots(n, d, w=None):
    """Check the exact inequalities along sample chains of the analytic proof."""
    nt = size(n, d)
    s = tangent(n, d)
    m = n-1
    L = (m-1)*(d-1)
    M = nt*m//(m+d)
    for r in {nt//s, (nt+s-1)//s}:
        E = r*s-nt
        use_triples = d >= 5 and n >= 6
        a = (M-m*r+(33 if use_triples else 0)+L-1)//L
        b = r-a
        delta = m*r+L*a-M
        if use_triples:
            q = (-delta) % 4
            p = (delta-11*q)//4
        else:
            assert abs(E) > 3
            p, q = (delta+(3 if E < 0 else 0))//4, 0
        e = delta-4*p-11*q
        assert min(E, 0) <= e <= max(E, 0)
        assert min(p, q, a-2*p-3*q, b) >= 0
        assert fits(nt-M, [(b, tangent(n, d-1)), (q, 3*d+11), (p, 2*d+4)])
        T = M
        for t in range(m, w or 3, -1):
            h = t-1
            trace = T*h//(t+d-1)
            cap = trace//(d*h)
            if w is not None and h < 4*w:
                cap = 4*(h-w)*trace//(3*d*h*h)
            if h == 3:
                cap = 12
            nxt = exact_count(h, d, cap, trace)
            marker = n-t
            links = (p, q) if marker <= 2 else (0, 0)
            assert step(t, d, T, (a, b), nxt, links, marker)
            T, (a, b) = trace, nxt
        if w is not None:
            assert a == 0 and w*b == T
        else:
            assert ternary(d, a, b, p if n == 5 else 0)


# The second proof uses induction on n+d. Only a strictly smaller format
# can invoke the ordinary tangent theorem in an auxiliary state.
N, s = size, tangent


def loss(k):
    return 2*k*(k-1)


def links(g):
    return sum(map(loss,g))


class State(NamedTuple):
    n: int
    d: int
    a: int = 0      # unlinked T
    b: int = 0      # unlinked B
    z: int = 0      # paired B with one overlap
    g: tuple = ()   # sizes of T groups with quadratic cores
    h: tuple = ()   # sizes of B groups with quadratic cores
    w: tuple = ()   # sizes of difference groups W
    y: int = 0      # 1 for a binary tangent Y, -1 for a power multiplier B
    u: int = 0      # E with one multiplicity u+1, if positive

    def cost(self):
        n,d,a,b,z,g,h,w,y,u = self
        return (s(n,d)*(a+sum(g)+(y==1)) - links(g) + n*(b+sum(h)+(y==-1))
                + (2*n-1)*z + (d+1)*sum(w) + links(w) + (s(n,d-u) if u else 0))

    def balance(self):
        return self.cost()-N(self.n,self.d)

    def valid(self):
        n,d,a,b,z,g,h,w,y,u = self
        return (min(a,b,z)>=0 and n>=3 and d>=3 and 0<=u<d-1 and y in (-1,0,1)
                and not (y and u) and all(k>=2 for k in g+h+w)
                and all(n>=2*k for k in g+w) and all(n>=2*k or k==2 for k in h)
                and (d>=4 or not h))


def insertion(P):
    """Sort batches largest first. A known pure T list may be inserted first."""
    n,d,a,b,z,g,h,w,y,u = P
    t = s(n,d)
    fam = [(k*t-loss(k),c,False) for k,c in Counter(g).items()]
    fam += [(k*n,c,False) for k,c in Counter(h).items()]
    fam += [(k*(d+1)+loss(k),c,False) for k,c in Counter(w).items()]
    fam += [(t,a,True),(t,int(y==1),False),(s(n,d-u),int(bool(u)),False),
            (n,b,False),(n,int(y==-1),False),(2*n-1,z,False)]
    room = N(n,d)
    largest = 0
    for v,c,pure in sorted(fam, reverse=True):
        if not c:
            continue
        before = room-(c-1)*v
        if largest:
            if before <= (v-1)*max(largest,v):
                return False
        elif not pure and c>1 and before <= v*(v-1)//2:
            return False
        room = before-v
        largest = max(v,largest)
    return room>=0


def binary_children(P):
    """Trace in two variables. The degree decreases on the residual branch."""
    n,d,a,b,z,g,h,w,y,u = P
    assert n==3 and d>=4 and not (g or w)
    if u or (h and d<=4):
        return
    E = P.balance()
    aa = a+z+(y==1)
    for off in range(min(b+sum(h),(d+2+max(0,E))//2-aa),-1,-1):
        for ell in (0,1):
            p = min(len(h),(off-2*ell)//2)
            if p<0 or off-2*p>b:
                continue
            trace = 2*(aa+off)-ell
            if not min(0,E)<=trace-d-1<=max(0,E):
                continue
            assert 2*ell <= off-2*p <= b
            R = State(n,d-1,a,b-off+2*p+z,h=h[p:],y=y)
            assert trace+R.cost()+off+ell == P.cost()
            if R.balance()<=0:
                yield R


def cubic_child(P):
    """An ordinary cubic trace with smaller groups, or a power multiplier."""
    n,d,a,b,z,g,h,w,y,u = P
    assert d==3
    if P.balance()>0 or n<=3 or z or h or u or w:
        return None
    if g and not y:
        k = g[0]
        if sum(2*j+1 for j in g[1:]) <= n-2*k:
            Q = State(n-1,d,a,b+k,g=g[1:])
            special = 2*k*n-comb(2*k,2)+3*sum(g[1:])
            assert P.cost() == Q.cost()+special+3*a+b
            return Q
    if y and not g:
        Q = State(n-1,d,a,b,y=-1 if y>0 else 0)
        assert P.cost() == Q.cost()+(2*n-1 if y>0 else n)+3*a+b
        return Q
    return None


def cuts(P):
    """Ordinary and linked T, B, Z split. Only tested candidates are used."""
    n,d,a,b,z,g,h,w,y,u = P
    assert d>=4 and n>=4
    q, E = n-1, P.balance()
    for keep in ([0,len(h)] if h and all(k==2 for k in h) else [0]):
        # The first keep B groups go off the cut in whole pairs.
        h1 = g+h[:keep]
        h2 = h[keep:] if d>4 else ()
        T0 = State(q,d,0,a+z,h=h1,w=w,y=-1 if y>0 else 0)
        D = (d-1)*(q-1)
        r = -T0.balance()
        cap = min(a,(r+max(0,E))//D)
        low = max(0,(r+min(0,E)-b*q+D-1)//D)
        if cap<low:
            continue
        mid = max(low,min(cap,(r-b*q+D-1)//D))
        width = 7 if not h and not w and q<=20 else 3
        for t in dict.fromkeys([mid,cap,low]+list(range(mid+1,min(mid+width,cap+1)))):
            x = r-t*D
            choices = {min(b,(x+max(0,E))//q), max(0,(x+q-1)//q),
                       max(0,(x+min(0,E)+q-1)//q)}
            for j in sorted(choices, reverse=True):
                if not 0<=j<=b:
                    continue
                for ell in sorted({0,max(0,j*q-x-max(0,E)),j*q-x}):
                    e = j*q-x-ell
                    if ell<0 or 2*ell>j or not min(E,0)<=e<=max(E,0):
                        continue
                    assert 0<=t<=a
                    T = T0._replace(a=t,b=a-t+j-2*ell+z,z=ell)
                    R = State(n,d-1,a-t+(u==1),b-j+z+(sum(h[keep:]) if d==4 else 0),
                              g=g,h=h2,y=y if not u else int(u>1))
                    assert T.balance()==e
                    free = d*t+j+ell+sum(h[:keep])
                    extra = s(n,d-1)-s(n,d-u) if u else 0
                    assert extra>=0 and T.cost()+R.cost()+free==P.cost()+extra
                    if R.balance()<=0:
                        yield T,R


def partition(n,p):
    """Express p as a sum of binomial coefficients k choose 2."""
    g = []
    while p>0:
        k = 2
        while k*(k+1)//2<=p and 2*(k+1)<=n-1:
            k += 1
        g.append(k)
        p -= k*(k-1)//2
    return tuple(g)


def root_cuts(P):
    n,d,r = P[:3]
    q = n-1
    L = (q-1)*(d-1)
    M = N(q,d)
    E = P.balance()
    base = (M-q*r)//L
    options = []
    for f in range(max(0,base),min(r,base+4)+1):
        for u in range(d-1):
            x = q*r+f*L-M-u*(q-1)
            p = max(0,(x-max(E,0)+3)//4)
            if min(E,0)<=x-4*p<=max(E,0):
                options.append((p,u,f))
    for p,u,f in sorted(options):
        for g in dict.fromkeys((partition(n,p),(2,)*p)):
            a = f-sum(g)-(u>0)
            if a<0:
                continue
            T = State(q,d,a,r-f,g=g,u=u)
            R = State(n,d-1,r-f+(0<u<=2),w=g,y=int(u>2))
            assert links(g)==4*p and min(E,0)<=T.balance()<=max(E,0)
            extra = s(n,d-1)-s(n,d)+s(q,d-u) if u else 0
            assert extra>=0 and T.cost()+R.cost()+a*d==P.cost()+extra
            if R.balance()<=0:
                yield T,R


# A successful search returns a derivation. Only used leaves are tested,
# and every node is rechecked below before the result is accepted.
@lru_cache(None)
def search(P):
    if not P.valid():
        return None
    n,d,a,b,z,g,h,w,y,u = P
    if not (z or g or h or w or u or y):
        if not b:
            return ('ordinary',)
        if not a and (d>=5 or n>=6):
            return ('powers',)
        if (a+b)*s(n,d)<=N(n,d):
            return ('contain',)
    if P.balance()<=0 and insertion(P):
        return ('margin',)
    if w and P.balance()<0:
        Q = P._replace(w=(),g=w+g)
        if Q.balance()<=0 and search(Q):
            return ('promote',Q)
    if d==3:
        Q = cubic_child(P)
        if Q and Q.balance()<=0 and P.cost()-Q.cost()<=N(n,2) and search(Q):
            return ('cubic',Q)
    elif n==3:
        for Q in binary_children(P):
            if search(Q):
                return ('binary',Q)
    else:
        for T,R in cuts(P):
            if T.valid() and search(R) and search(T):
                return ('cut',T,R)
    if d==3 and len(g)>1 and 2*sum(g)+len(g)>n:
        return None
    if N(n,d)<=(2925 if d==3 else (1800 if n>=10 else 850)):
        return ('matrix',)
    return None


def find_root(P):
    if P[:2] in ((6,11),(12,5)):
        return ('direct',)
    for T,R in root_cuts(P):
        if search(R) and search(T):
            return ('root',T,R)
    return None


def lists(P,gen):
    """Vcols are multiplied by each variable. Plain columns are used as given."""
    n,d,a,b,z,g,h,w,y,u=P
    def forms(m):return [gen() for i in range(m)]
    def T(fs):
        return [fs[:i]+fs[i+1:] for i in range(len(fs))]
    Vcols=[]
    plain=[]
    for _ in range(a):Vcols.extend(T(forms(d)))
    for _ in range(b):Vcols.append(forms(d-1))
    for _ in range(z):
        U=forms(d-2)
        Vcols.extend(U+[f] for f in forms(2))
    for k in g:
        U=forms(d-2)
        for j in range(k):Vcols.extend(T(U+forms(2)))
    for k in h:
        U=forms(d-3)
        for j in range(k):Vcols.append(U+forms(2))
    for k in w:
        U=forms(d-1)
        letters=forms(2*k)
        plain.extend(U+[x] for x in letters)
        for i in range(k):
            plain.extend(J+letters[2*i:2*i+2] for J in T(U))
            for j in range(i):
                for r in range(2):
                    for t in range(2):
                        plain.append(U[1:]+[letters[2*i+r],letters[2*j+t]])
    if y==1:
        x,t=forms(2)
        Vcols.extend([x]*i+[t]*(d-1-i) for i in range(d))
    if y==-1:Vcols.append([gen()]*(d-1))
    if u:
        L=forms(d-u)
        Vcols.extend([L[0]]*u+F for F in T(L))
    return Vcols,plain

def mersenne_rank(P,seed):
    rng=Random(seed)
    n,d=P[:2]
    p=8191
    # Mersenne p
    w=p.bit_length()
    assert p==(1<<w)-1
    G=d+1
    xs=[G**i for i in range(n)]
    def gen():
        return [1]+[rng.randrange(p) for i in range(n-1)]
    V,D=lists(P,gen)
    idx={sum(t):i for i,t in enumerate(combinations_with_replacement(xs,d))}
    L=len(idx)
    assert L==N(n,d)
    # 2*w+1 bits per coefficient, keep low w bits
    m=2*w+1
    mask0=((1<<(m*L))-1)//((1<<m)-1)
    low=mask0*p
    one=mask0<<w
    # reduce modulo p from values <= p^2+p
    def mod(v):
        v=(v&low)+((v>>w)&low)
        # fold max 2p back to p or less
        v=(v&low)+((v>>w)&mask0)
        # change p to zero
        return v-((((v+mask0)&one)>>w)*p)
    piv={}
    def step(v):
        while v:
            i=(v.bit_length()-1)//m
            a=(v>>(m*i))
            if i not in piv:
                piv[i]=mod(v*pow(a,-1,p))
                assert piv[i]>>(i*m)==1
                break
            v=mod(v+(p-a)*piv[i])
            assert v.bit_length()<=i*m
    for fs in V+D:
        assert len(fs) in (d-1,d)
        values={0:1}
        for f in fs:
            u={}
            for x,c in zip(xs,f):
                for b,h1 in values.items():
                    k=x+b
                    u[k]=u.get(k,0)+h1*c
            values={b:h1%p for b,h1 in u.items() if h1%p}
        for x in xs if len(fs)==d-1 else [0]:
            v=sum(c<<(idx[x+b]*m) for b,c in values.items())
            step(v)
    return len(piv)

def binary(P,seed):
    rng=Random(seed)
    n,d=P[:2]
    xs=[(d+1)**i for i in range(n)]
    def gen():
        a=rng.randrange(1,(1<<n))
        return [x for j,x in enumerate(xs) if a&(1<<j)]
    V,D=lists(P,gen)
    idx={sum(t):1<<i for i,t in enumerate(combinations_with_replacement(xs,d))}
    L=len(idx)
    assert L==N(n,d)
    piv={}
    for fs in V+D:
        assert len(fs) in (d-1,d)
        values={0}
        for f in fs:
            u=set()
            for x in f:u.symmetric_difference_update({x+b for b in values})
            values=u
        for x in xs if len(fs)==d-1 else [0]:
            v=sum(idx[x+b] for b in values)
            while v:
                i=v.bit_length()
                if i in piv:v^=piv[i]
                else:
                    piv[i]=v
                    break
    return len(piv)


def octal_ranks(n, d, seed):
    """Packed ranks over F_2[u]/(u^3+u+1), with three bits per coordinate."""
    def twice(a):
        return ((a << 1) & 7) ^ (3 if (a & 4) else 0)

    def multiples(a, b, c):
        return (0, a, b, a^b, c, a^c, b^c, a^b^c)

    mul = [multiples(i, twice(i), twice(twice(i))) for i in range(8)]
    assert all(sorted(row) == list(range(8)) for row in mul[1:])
    columns = [(d+1)**i for i in range(n)]
    rows = [sum(w) for w in combinations_with_replacement(columns, d)]
    N = size(n, d)
    offsets = {w: 3*i for i, w in enumerate(rows)}
    assert len(offsets) == N
    high = ((1 << (3*N))-1)//7 << 2

    def scale(vec):
        top = vec & high
        return ((vec ^ top) << 1) ^ (top >> 1) ^ (top >> 2)

    rng = Random(seed)
    s = tangent(n, d)
    lo, hi = N//s, (N+s-1)//s
    basis = {}
    low = 0
    for block in range(hi):
        factors = []
        while len(factors) < d:
            coeffs = [1]+[rng.randrange(8) for _ in range(n-1)]
            f = [(x, y) for x, y in zip(columns, coeffs) if y]
            if f not in factors:
                factors.append(f)
        for i in range(d):
            poly = {0: 1}
            for f in factors[:i]+factors[i+1:]:
                tmp = {}
                for x, c in f:
                    values = mul[c]
                    for u, z in poly.items():
                        tmp[x+u] = tmp.get(x+u, 0) ^ values[z]
                poly = {u: z for u, z in tmp.items() if z}
            for x in columns:
                v = 0
                for u, z in poly.items():
                    v |= z << offsets[x+u]
                while v:
                    pivot = ((v.bit_length()-1)//3)*3
                    c = v >> pivot
                    if pivot in basis:
                        v ^= basis[pivot][c]
                    else:
                        v1 = scale(v)
                        table = multiples(v, v1, scale(v1))
                        ordered = [0]*8
                        for coeff, multiple in zip(mul[c], table):
                            ordered[coeff] = multiple
                        assert all(vec >> pivot == k for k, vec in enumerate(ordered))
                        basis[pivot] = ordered
                        break
        if block+1 <= lo and len(basis) != (block+1)*s:
            return len(basis), -1
        if block+1 == lo:
            low = len(basis)
    return low, len(basis)


def staged():
    """A fixed regression set, separate from the exhaustive domain."""
    low = {
        4: "23-174 176-177 179 181-185 187-188 193-196 198 200-204 206 208-210 212-215 218-220 222-223 228 246",
        5: "14-37 39-40",
        6: "11-26",
        7: "8-20",
        8: "8-17",
        9: "7-14",
        10: "7-12",
        11: "6-12",
        12: "6-13",
        13: "6-11",
        14: "6-11",
    }
    high = {
        5: "16-17 20 22 24-29 34-35 37 39-50 52-61 63-64 66-67 70-74 76-82 85 87-89 91-92 94 96-97 99-105 107-115 117-118 120-123 125-128 130-134 137-140 142-146 148-149 151-159 161 163-164 167-168 172-173 175-176 178 180-184 186-187 192-195 197 199 203 207",
        6: "15-22 24-32 34-36 38 42-43 45-50 52-53 55-56 58-59",
        7: "15-20 25 42 48 50 52 56 58",
        8: "16 50",
        9: "16 50",
    }
    def unpack(spec):
        for item in spec.split():
            ends = item.split('-')
            yield from range(int(ends[0]),int(ends[-1])+1)
    pairs = [(n,d) for d,line in low.items() for n in unpack(line)]
    pairs += [(n,d) for n,line in high.items() for d in unpack(line)]
    assert len(pairs)==len(set(pairs))==481
    return set(pairs)


def check_matrix(P):
    """A positive answer requires the actual full rank at the stated point."""
    n,d = P[:2]
    target = min(P.cost(),N(n,d))
    assert P.valid()
    if (n,d)==(6,11):
        assert P==State(6,11,78) and target==4368
        assert octal_ranks(6,11,237)==(4368,4368)
        return "integer via F8", 237
    if n>=10:
        for seed in ([6] if (n,d)==(12,5) else range(1,17)):
            if binary(P,seed)==target:
                return "integer via F2", seed
    else:
        if mersenne_rank(P,1)==target:
            return "prime 8191", 1
    raise AssertionError(("no witness", P, target))


def roots(n,d):
    v,t = N(n,d),s(n,d)
    return sorted({v//t,(v+t-1)//t})


def decode(P,T,R,first):
    """Recover allocations from the two proposed children without using search."""
    n,d,a,b,z,g,h,w,y,u = P
    q = n-1
    assert (T.n,T.d,R.n,R.d)==(q,d,n,d-1)
    assert R.balance()<=0
    assert min(0,P.balance())<=T.balance()<=max(0,P.balance())
    if first:
        assert P==State(n,d,a) and n>=5 and d>=4 and a in roots(n,d)
        assert T==State(q,d,T.a,T.b,g=T.g,u=T.u)
        assert T.a+T.b+sum(T.g)+int(T.u>0)==a
        assert R==State(n,d-1,T.b+int(0<T.u<=2),w=T.g,y=int(T.u>2))
        free = d*T.a
        extra = s(n,d-1)-(s(n,d)-s(q,d-T.u)) if T.u else 0
        assert extra == ((d-1-T.u)*(n-2) if T.u else 0)
    else:
        assert n>=4 and d>=4
        t,ell = T.a,T.z
        j = T.b-(a-t)-z+2*ell
        assert 0<=t<=a and 0<=2*ell<=j<=b
        k = len(T.h)-len(g)
        assert 0<=k<=len(h) and all(x==2 for x in h[:k])
        assert T==State(q,d,t,a-t+j+z-2*ell,ell,h=g+h[:k],w=w,y=-int(y==1))
        forced = h[k:]
        assert R==State(n,d-1,a-t+int(u==1),b-j+z+(sum(forced) if d==4 else 0),
                        g=g,h=forced if d>=5 else (),y=y if not u else int(u>1))
        free = d*t+j+ell+2*k
        extra = s(n,d-1)-s(n,d-u) if u else 0
        assert extra == ((u-1)*(n-1) if u else 0)
    assert R.cost()>=extra>=0 and T.cost()+R.cost()-extra+free==P.cost()
    assert (min(T.cost(),N(q,d)) + min(R.cost()-extra+free,N(n,d-1))
            == min(P.cost(),N(n,d)))


def decode_binary(P,R):
    n,d,a,b,z,g,h,w,y,u = P
    assert n==3 and d>=4 and not (g or w or u)
    assert all(k==2 for k in h) and (d>=5 or not h)
    p = len(h)-len(R.h)
    f = b+z-R.b
    assert 0<=p<=len(h) and 0<=f<=b
    assert R==State(n,d-1,a,b+z-f,h=h[p:],y=y) and R.balance()<=0
    off = f+2*p
    for ell in range(min(1,f//2)+1):
        trace = 2*(a+z+int(y==1)+off)-ell
        if min(trace,d+1)+min(R.cost()+off+ell,N(n,d-1))==min(P.cost(),N(n,d)):
            assert trace+R.cost()+off+ell==P.cost()
            return
    raise AssertionError((P,R))


def check_node(P,proof):
    """Recheck a selected node including the sign and all successor dimensions."""
    assert P.valid() and proof
    rule,*children = proof
    n,d,a,b,z,g,h,w,y,u = P
    E = P.balance()
    assert all(Q.valid() for Q in children)
    if rule!="promote":
        assert all(Q.n+Q.d<n+d for Q in children)
    if rule in ('ordinary','powers','contain'):
        assert not (children or z or g or h or w or y or u)
        if rule=='ordinary':
            assert not b
        if rule=='powers':
            assert not a and (d>=5 or n>=6)
        if rule=='contain':
            assert (a+b)*s(n,d)<=N(n,d)
    elif rule=='margin':
        assert not children and E<=0 and insertion(P)
    elif rule=='promote':
        assert w and children==[P._replace(w=(),g=w+g)]
        assert E<=children[0].balance()<=0
    elif rule=='cubic':
        assert children==[cubic_child(P)] and E<=0 and children[0].balance()<=0
        assert 0<=P.cost()-children[0].cost()<=N(n,2)
    elif rule=='binary':
        assert len(children)==1
        decode_binary(P,children[0])
    elif rule in ('root','cut'):
        T,R = children
        decode(P,T,R,rule=='root')
    elif rule in ('matrix','direct'):
        assert not children
        if rule=='direct':
            assert P in (State(6,11,78),State(12,5,78))
    else:
        raise AssertionError(rule)


@lru_cache(None)
def reaches_matrix(P):
    rule,*children = search(P)
    return rule=="matrix" or any(reaches_matrix(Q) for Q in children)


def route(derivation):
    """Classify a staged first cut and flag any matrix descendant."""
    if derivation[0]=="direct":
        return "D"
    _,T,R = derivation
    label = ("J" if T.g else "E") if T.u else ("G" if T.g else "O")
    return label.lower() if reaches_matrix(T) or reaches_matrix(R) else label


def main(witnesses=None):
    """Return the recursive derivations and optionally collect matrix witnesses."""
    assert all(8191%i for i in range(2,91))
    assert N(4,6000)>=4*10*6000**2*25
    assert N(5,6000)>=5*50*6000**2*36
    assert analytic_boundary(4)==76790
    for n in (5,6,7,8,15):
        tail_spots(n,6000)
    for d in (4,5,6,7,10,21,60,5999):
        n = analytic_boundary(d)
        tail_spots(n,d,(n-2)//4)

    initial = staged()
    pending = set()
    total = 0
    for d in range(4,6000):
        boundary = analytic_boundary(d)
        w = (boundary-2)//4
        assert w>=5 and gcd(w,d)==1 and N(w,d)%w==0
        assert N(w,d)>=50*d*d*w*(w+1)**2
        total += boundary-5
        pending.update((n,d) for n in finite_row(d))
    assert total==193668 and len(pending)==832
    assert initial-pending=={(6,53),(6,55),(6,59)}
    print("Finite domain",total,"row certificates",total-len(pending),
          "further checks",len(pending),flush=True)

    # This set is filled only with states strictly below a root in n+d.
    seen = set()
    counts = Counter()
    leaves = set()
    quadratic_slacks = []
    def visit(Q):
        if Q in seen:
            return
        result = search(Q)
        check_node(Q,result)
        kind,*descendants = result
        counts[kind] += 1
        if kind=='cubic':
            quadratic_slacks.append(N(Q.n,2)-Q.cost()+descendants[0].cost())
        if kind=='matrix':
            leaves.add(Q)
        for child in descendants:
            visit(child)
        seen.add(Q)

    checked = {}
    for n,d in sorted(pending | initial,key=lambda pair:(sum(pair),pair)):
        for r in roots(n,d):
            P = State(n,d,r)
            result = find_root(P)
            assert result, ("no transition",P)
            check_node(P,result)
            if result[0]=='direct':
                leaves.add(P)
            else:
                assert result[0]=='root'
                for Q in result[1:]:
                    assert Q.n+Q.d<n+d
                    visit(Q)
            checked[n,d,r] = result
    assert min(quadratic_slacks)==4 and len(quadratic_slacks)==202
    assert len(checked)==1628 and len(seen)==73216 and len(leaves)==150
    assert dict(counts)==dict(cut=28767, binary=23607, contain=12303, margin=5628,
                              promote=19, ordinary=1216, powers=1326, cubic=202, matrix=148)
    assert leaves-seen=={State(6,11,78), State(12,5,78)}
    assert len(leaves & seen)==148 and max(N(Q.n,Q.d) for Q in leaves & seen)<=2925
    print("Distinct critical-rank tests",len(checked),"auxiliary states",len(seen))
    print("Auxiliary rules",sorted(counts.items()),flush=True)
    fields = Counter()
    for Q in sorted(leaves):
        field, seed = check_matrix(Q)
        fields[field] += 1
        if witnesses is not None:
            witnesses.append(dict(state=Q._asdict(), field=field, seed=seed,
                                  rank=min(Q.cost(),N(Q.n,Q.d))))
    assert dict(fields)=={"integer via F2":102, "integer via F8":1, "prime 8191":47}
    print("Reconstructed matrices",len(leaves),sorted(fields.items()))
    assert all((n,d,r) in checked for n,d in pending for r in roots(n,d))
    remaining = {(n,d) for n,d in initial
                 if any((n,d,r) not in checked for r in roots(n,d))}
    assert not remaining
    symbols = Counter(route(checked[n,d,r]) for n,d in initial for r in roots(n,d))
    assert symbols==dict(O=445,o=84,E=210,e=127,G=10,g=8,J=35,j=14,D=1)
    print("Staged rank routes",sorted(symbols.items()))
    print("Staged formats",len(initial),"with",sum(len(roots(*p)) for p in initial),
          f"critical-rank tests. Remaining {len(remaining)} / {len(initial)}.")
    print("Finite domain exhausted. Sampled analytic chains verified.")
    return checked


if __name__=="__main__":
    main()
