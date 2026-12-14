"""Finite part of the affine obstruction. Run with Python 3.10+ and assertions.
Global rank and torsion are certified separately by rank_check.py.
"""
import csv
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
G2 = BASE/'unbounded/genus2'
sys.path.insert(0, str(G2))
import directions as dr
import jet

if not __debug__:
    raise RuntimeError("Enable assertions.")
EXTRA = {'S0378','S0658','S1223','S2983','S3201','S3322'}


def inputs():
    old = {r['id']: tuple(map(Q, r['T'])) for r in json.loads((G2/'jets.json').read_text())
           if r['id'] != 'S3457'}
    assert len(old) == 65 and not set(old) & EXTRA
    with (HERE/'primes.csv').open(newline='') as f:
        meta = list(csv.DictReader(f))
    assert len(meta) == 71 and {r['id'] for r in meta} == set(old) | EXTRA
    with (BASE/'last-pair/tables/screen.csv').open(newline='') as f:
        T = {r['id']:tuple(map(Q,r['canonical_values'].split()))
             for r in csv.DictReader(f) if r['id'] in old or r['id'] in EXTRA}
    assert T.keys() == set(old) | EXTRA and all(T[i] == old[i] for i in old)
    normalized = set()
    for t in T.values():
        assert len(t) == len(set(t)) == 6 and 0 not in t
        for a,b in combinations(t,2):
            assert jet.square(1+a*b)
        # A nonconstant map vanishing at the last entry would give these ratios.
        assert not all(jet.square((z-t[-1])/(t[0]-t[-1])) for z in t[:-1])
        seq = sorted((v-min(t))/(max(t)-min(t)) for v in t)
        normalized.add(min(tuple(seq),tuple(1-v for v in seq[::-1])))
    assert len(normalized) == 71
    return meta,T


def residues(t,p):
    assert p > 2 and all(p % j for j in range(2,isqrt(p)+1))
    d = [jet.red(v-t[-1],p) for v in t[:-1]]
    assert len(set(d)|{0}) == 6
    sq = {j*j%p for j in range(p)}
    allowed = [x for x in range(p) if all((1+x*u)%p in sq for u in d)]
    # A nonintegral parameter forces all five leading units into one class.
    if len({u in sq for u in d}) == 1:
        allowed.append(-1)  # point at infinity on the odd-degree curve
    return allowed,d


def at_prime(t,p):
    """Output x, order(2D_x), signed discrete log relative to 2D_0 if it exists."""
    allowed,d = residues(t,p)
    f = jet.poly(t,p)
    n = jet.order(f,p)
    h = n//gcd(2,n)
    orders = {}
    for x in allowed:
        if x == -1 or any((1+u*x)%p == 0 for u in d):
            orders[x] = 1
        else:
            # Change origin to x and rescale the ordinate to 1.
            g = [1]
            for u in d:
                g = jet.mul(g,[1,u*pow(1+u*x,-1,p)],p)
            m = jet.order(g,p)
            orders[x] = m//gcd(2,m)
    assert orders[0] == h and h > 1
    # In a cyclic subgroup, an element whose order divides h belongs to <2D_0>.
    logs = {x:0 for x,v in orders.items() if v == 1}
    M = dr.Model(f,p,p)
    D = ([1],[0,0])
    for k in range(1, h//2+1):
        D = M.increment(M.increment(D))
        u = D[0]
        if len(u) == 3 and (u[1]*u[1]-4*u[0])%p == 0:
            x = -u[1]*pow(2,-1,p)%p
            if x in orders:
                assert orders[x] == h//gcd(h,k)
                logs[x] = k
    assert logs[0] == 1
    return [[x,v,logs.get(x)] for x,v in orders.items()]


def primes(m):
    for l in range(2,isqrt(m)+1):
        if m%l == 0:
            yield l
            while m%l == 0:
                m //= l
    if m > 1:
        yield m


def val(m,l):
    assert m > 0
    e = 0
    while m%l == 0:
        m //= l
        e += 1
    return e


def survives(h,row):
    _,m,k = row
    return h%m != 0 or k is not None


def compatible(h,rx,g,ry,ratios=True):
    """A necessary condition for a common primitive pair (s,t) of coefficients."""
    _,m,k = rx
    _,n,j = ry
    for l in set(primes(h*m*g*n)):
        a,b,c,d = [val(t,l) for t in (h,m,g,n)]
        # For a>0, difference v_l(t)-v_l(s) is >=a-b. For b>0 it is <=a-b.
        if a and d and a-b > c-d:
            return False
        if b and c and c-d > a-b:
            return False
    if ratios and k is not None and j is not None:
        w = gcd(h,g)
        if (k-j)%w and (k+j)%w:
            return False
    return True


def direction(t,p,n):
    f = jet.poly(t,p*p)
    assert dr.Model(f,p,p).order() == n
    M = dr.Model(f,p,p*p)
    for D in M.translations():
        try:
            E = M.shifted(D,n)
            return M.direction(D,E)
        except dr.ExceptionalChart:
            continue
    raise ArithmeticError("No auxiliary divisor")


def verify(row,t):
    p,q,n,b = [int(row[k]) for k in ('prime','aux','order','second')]
    a,d = direction(t,p,n)
    assert d == b != 0
    P = at_prime(t,p)
    h = P[0][1]
    T = [r for r in P[1:] if survives(h,r)]
    data = {str(p):P}
    if not q:
        assert not T
        mode = 'simple' if len(P)==1 else 'single'
    else:
        assert p != q and T
        S = at_prime(t,q)
        data[str(q)] = S
        g = S[0][1]
        U = [r for r in S if survives(g,r)]
        assert U and U[0][0] == 0
        assert all(not compatible(h,x,g,y) for x in T for y in U)
        mode = 'pair' if all(not compatible(h,x,g,y,False)
                             for x in T for y in U) else 'ratio'
    assert mode == row['method']
    return {'direction':[a,d], 'reductions':data}


def run():
    meta,ts = inputs()
    out = {}
    for r in meta:
        key = r['id']
        out[key] = verify(r,ts[key])
    print("Distinct affine classes:",len(out))
    print("Local checks:",dict(Counter(r['method'] for r in meta)))
    print("Five-point deletions witnessed by 1+a*t:",6*len(out))
    dest = HERE/'reductions.json'
    if sys.argv[1:] == ['--build']:
        dest.write_text(json.dumps(out,indent=1)+'\n')
    else:
        assert len(sys.argv)==1 and out == json.loads(dest.read_text())
        print("All recorded local certificates reproduced.")
    print("This test uses the separate rank-one and torsion inputs.")


if __name__ == '__main__':
    run()
