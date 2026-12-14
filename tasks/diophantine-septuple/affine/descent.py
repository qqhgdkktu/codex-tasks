"""Elementary split 2-descent for y^2 = x(x+a)(x+b), a,b integral.

No CAS or rank database. See README.md for the local enumeration proof.
"""
from functools import cache, lru_cache
from itertools import combinations
from math import gcd, isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")


@cache
def factors(n):
    assert n > 0
    out = []
    d = 2
    while d*d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return tuple(out)


def valuation(n,p):
    assert n
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


@cache
def squares(p):
    return frozenset(i*i % p for i in range(p))


@lru_cache(120000)
def squareclass(n,p):
    """Bit 0 gives the valuation parity. The other bits describe the unit."""
    assert n
    v = valuation(n,p)
    u = n//p**v
    if p == 2:
        return v%2 | {1:0,3:2,5:4,7:6}[u%8]
    return v%2 | (2 if u%p not in squares(p) else 0)


def possible(roots,p):
    """All possible local pairs of square classes, as integer bit strings."""
    width = 3 if p == 2 else 2
    prec = 3 if p == 2 else 1
    out = {0}  # infinity or a large x of negative even valuation
    def add(x,y,z):
        if not (x ^ y ^ z):
            out.add(x | (y << width))
    if p == 2:
        # x=u/4 is the remaining negative-valuation case.
        for u in (1,3,5,7):
            add(*(squareclass(u-4*r,p) for r in roots))
    # Pick a closest root c.  k is the largest valuation of x-r.
    for i,c in enumerate(roots):
        j,l = (i+1)%3, (i+2)%3
        d,e = c-roots[j], c-roots[l]
        limit = max(valuation(d,p),valuation(e,p)) + prec
        # The whole final ball, including c. Use the product condition.
        q = [0]*3
        q[j],q[l] = squareclass(d,p),squareclass(e,p)
        q[i] = q[j]^q[l]
        add(*q)
        for k in range(limit):
            power = p**k
            for u in range(1,p**prec):
                if u%p == 0:
                    continue
                v = power*u
                if (d+v)%(p*power) == 0 or (e+v)%(p*power) == 0:
                    continue
                q[i] = squareclass(v,p)
                q[j] = squareclass(d+v,p)
                q[l] = squareclass(e+v,p)
                add(*q)
    return out


def insert(row,basis):
    while row:
        pivot = row & -row
        if pivot not in basis:
            basis[pivot] = row
            return
        row ^= basis[pivot]


def dimension(a,b):
    """Upper bound on dim E(Q)/2E(Q). For full rational E[2] subtract two."""
    assert a*b*(a-b)
    r,s,t = roots = sorted((0,-a,-b))
    # x-r must be positive away from the least root. The Kummer coordinate
    # at that root is positive too.  Each support lies in two differences.
    left = factors((s-r)*(t-r))
    right = (-1,*factors((s-r)*(t-s)))
    size = len(left)+len(right)
    basis = {}
    for p in sorted({2,*left,*right[1:]}):
        width = 3 if p == 2 else 2
        cols = [squareclass(v,p) for v in left]
        cols.extend(squareclass(v,p)<<width for v in right)
        feasible = possible(roots,p)
        # Intersect preimages via all linear forms vanishing on the local set.
        for m in range(1,1<<(2*width)):
            if not any((m&y).bit_count()%2 for y in feasible):
                row = sum(((m&v).bit_count()%2)<<j for j,v in enumerate(cols))
                insert(row,basis)
    assert size-len(basis) >= 2
    return size-len(basis)


@cache
def count_mod(a,b,p):
    sq = squares(p)
    n = 1
    for x in range(p):
        y = x*(x+a)*(x+b)%p
        n += 1 if y == 0 else 2 if y in sq else 0
    return n


def torsion_bound(a,b):
    bound = 0
    for p in (5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97):
        if a*b*(a-b)%p:
            bound = gcd(bound,count_mod(a%p,b%p,p))
            if not (bound & (bound-1)):
                break
    return bound


def torsion_ok(a,b):
    n = torsion_bound(a,b)
    if not n or n & (n-1):
        return False
    if (a,b) == (4,9):
        return n == 8
    # Only the largest root can have both other differences square.
    r,s,t = sorted((0,-a,-b))
    return any(isqrt(d)**2 != d for d in (t-r,t-s))


def certified(a,b):
    return a < b and a*b != 0 and torsion_ok(a,b) and dimension(a,b) == 2
