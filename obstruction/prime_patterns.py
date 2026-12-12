"""Finite cross-checks for the two prime constructions in §4 of the second edition.

Only the mathematical argument proves infinitude. These checks do not import
the derivation of the character rows. They use the general descent programs.
"""
from collections import Counter
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import sys
from descent import rank_bound
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'independent'))
from rank import rank_bound as independent_bound


def sieve(maximum):
    ok = bytearray(b'\x01')*(maximum+1)
    ok[0:2] = bytes(2)
    for p in range(2, isqrt(maximum)+1):
        if ok[p]:
            ok[p*p::p] = bytes(maximum//p-p+1)
    return ok


def parameters(X):
    ok = sieve(X)
    for p in range(5, X//2+1, 24):
        if not ok[p]:
            continue
        for q in range((39-2*p) % 72, 2*p, 72):
            r, s = 2*p-q, (2*p+q)//3
            if ok[q] and ok[r] and ok[s]:
                assert len({p,q,r,s}) == 4 and gcd(2*p,q) == 1
                yield p,q,r,s


def prime(n):
    return n > 1 and all(n%d for d in range(2, isqrt(n)+1))


def count(X):
    counts = Counter()
    for p,q,r,s in parameters(X):
        assert (p%24, q%24, r%24, s%24) == (5,5,5,13)
        assert 2*p-q == r and 2*p+q == 3*s
        assert rank_bound(2*p,q) == independent_bound(2*p,q) == 0
        counts[p%72,q%72] += 1
    return counts


def squares():
    # A finite square of parameters, including its lower edges.
    rows = []
    for i,j in product(range(60), repeat=2):
        p,q = 113+600*i, 37+600*j
        m,n = p+6*q, 6*q-p
        assert m%5 == 0
        if not all(map(prime, (m//5,n,p,q))):
            continue
        R = p*p+36*q*q
        assert (m//5%120,n%120,p%120,q%120,R%120) == (67,109,113,37,13)
        if prime(R):
            assert n>0 and m>n and gcd(m,n)==1
            assert m*m+n*n==2*R and isqrt(2*R)**2 != 2*R
            assert rank_bound(m*m,n*n)==independent_bound(m*m,n*n)==0
            rows.append((m,n,R))
    assert (335,109,62053) in rows
    # Second small control is outside the chosen sublattice for P and Q.
    m,n=1535,349
    p,q=(m-n)//2,(m+n)//12
    R=(m*m+n*n)//2
    assert (m//5%120,n%120,p%120,q%120,R%120)==(67,109,113,37,13)
    assert m-n==2*p and m+n==12*q and all(map(prime,(m//5,n,p,q,R)))
    assert rank_bound(m*m,n*n)==independent_bound(m*m,n*n)==0
    return rows


def factors():
    # Check the two local root counts on complete residue planes.
    for l in filter(prime,range(2,98)):
        for a,b in [(5,29),(29,53),(53,5)]:
            p0 = [(a+72*i,b+72*j) for i,j in product(range(l),repeat=2)]
            good = sum(bool(p*q*(2*p-q)*((2*p+q)//3) % l) for p,q in p0)
            assert good == (l*l if l in (2,3) else (l-1)*(l-3))
        p0 = [(113+600*i,37+600*j) for i,j in product(range(l),repeat=2)]
        good = sum(bool(p*q*((p+6*q)//5)*(6*q-p)*(p*p+36*q*q) % l) for p,q in p0)
        assert good == (l*l if l in (2,3,5) else (l-1)*(l+1-(6 if l%4==1 else 4)))


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Enable assertions.')
    factors()
    print('Local factors through 97 agree.')
    for X,total in [(100,1),(1000,9),(10000,198),(100000,7489)]:
        c = count(X)
        assert sum(c.values()) == total
        print(X, total, sorted(c.items()))
    print('Square family, 0 <= i,j < 60:',squares())
