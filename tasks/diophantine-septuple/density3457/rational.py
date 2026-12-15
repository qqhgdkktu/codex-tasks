"""Finite two-descent on eleven split cubic curves, using Python integers."""
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt, lcm, prod

if not __debug__:
    raise SystemExit("Assertions required")

R = (-2673, 972, 1100)
S = 1296
A, B = -1056, Q(3861, 4)
H = lambda x: Q(x * (x-A) * (x-B), (x-S)**2)
W = tuple(H(x) for x in R)
assert W == (Q(-3993,4), Q(507,4), Q(33275,4))

# number of moving factors, square class, indices of chosen fixed roots
rows = [(1, 1, (0,2)), (1,-3,(0,2)), (1,-11,(0,1)),
        (2,1,(0,)), (2,-3,(0,)), (2,-11,(1,)), (2,33,(1,)),
        (3,1,(0,2)), (3,-3,(0,1)), (3,-11,(0,1)), (3,33,(0,1))]

def factors(z):
    z = abs(z)
    assert z
    p = 2
    while p*p <= z:
        if not z%p:
            yield p
            while not z%p:
                z //= p
        p += 1
    if z != 1:
        yield z

def sf(x):
    x = Q(x)
    n = x.numerator*x.denominator
    assert n
    for p in factors(n):
        while n % (p*p) == 0:
            n //= p*p
    return n

def roots(h, d, I):
    fixed = W if h == 3 else R
    selected = [fixed[i] for i in I]
    D = sf(d * (1 if h == 2 else 33) * prod(-u for u in selected))
    L = ([A,B] if h == 2 else [0]) + selected
    raw = [D*Q(x-L[0]) for x in L]
    den = lcm(*(x.denominator for x in raw))
    rr = [int(x*den**2) for x in raw]
    u = gcd(*rr)
    scale = u // sf(u)
    assert isqrt(scale)**2 == scale
    return D, tuple(sorted(x//scale for x in rr))

def classes(rr):
    T = {(1,1,1), (1,-1,-1)}
    for p in sorted(set(factors(prod(b-a for a,b in combinations(rr,2))))):
        new = set(T)
        for i,j in combinations(range(3), 2):
            if (rr[i]-rr[j])%p == 0:
                for t in T:
                    v = list(t)
                    v[i] *= p
                    v[j] *= p
                    new.add(tuple(v))
        T = new
    return T

def diagrams(rr, p, k):
    # Local signatures of x-e_i for integral x, with zero a wildcard.
    # For p=2, x=u/4 with odd u is a separate chart.
    m = p**k
    sq = {a*a%m for a in range(m)}
    codes = (1,3,5,7,2,6,10,14) if p == 2 else (
        1, next(a for a in range(2,p) if pow(a,(p-1)//2,p)!=1))
    if p != 2:
        codes += tuple(p*a for a in codes)
    labels = [0]*m
    for j,c in enumerate(codes):
        for u in sq:
            labels[u*c%m] |= 1<<j
    def code(d):
        assert d%(p*p)
        v = int(d%p == 0)
        x = d//p**v
        return 1 << (4*v+(x%8)//2 if p==2 else 2*v+int(pow(x,(p-1)//2,p)!=1))
    allowed = {(1,1,1)}  # negative valuation, except the extra 2-adic chart
    for b in ([1,2] if p==2 else [1]):
        for a in range(0 if b==1 else 1, m, b):
            bits = tuple(labels[(a-r*b*b)%m] for r in rr)
            if all(bits):
                allowed.add(bits)
    def accept(t):
        j,k,l = map(code,t)
        return any(a&j and b&k and c&l for a,b,c in allowed)
    return accept

def group_count(rr,p):
    return 1+sum(sum((y*y-prod(x-u for u in rr))%p==0 for y in range(p))
                 for x in range(p))

def check(h,d,I):
    D,rr = roots(h,d,I)
    T = classes(rr)
    counts = [len(T)]
    for p,k in [(2,8),(3,6),(5,4),(7,4),(11,4),(13,3)]:
        T = set(filter(diagrams(rr,p,k), T))
        counts.append(len(T))
        if len(T) <= 4:
            break
    assert len(T)==4,(rr,T)
    tors = 0
    reductions = []
    for p in (17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97):
        if len({x%p for x in rr})<3:
            continue
        n = group_count(rr,p)
        if gcd(n,tors) != tors:
            reductions.append((p,n))
            tors = gcd(n,tors)
        if tors & (tors-1)==0:
            break
    assert tors and tors & (tors-1)==0, (rr,tors)
    # No nonzero two-torsion point is a double.
    for r in rr:
        assert any(sf(r-z)!=1 for z in rr if r!=z)
    print(h,d,D,rr,counts,reductions)

if __name__ == '__main__':
    assert {(h,d) for h,d,I in rows}|{(1,33)} == {
        (h,d) for h in range(1,4) for d in (1,-3,-11,33)}
    for row in rows:
        check(*row)
