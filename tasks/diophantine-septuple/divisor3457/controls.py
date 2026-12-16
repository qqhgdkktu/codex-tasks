"""Positive controls on the curve, exact small-box and large endpoint checks."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, lcm, prod
from pathlib import Path
from random import Random
import sys
import search as S

D = S.D


def times(f, g):
    c = [Q(0)] * (len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            c[i+j] += a*b
    return c


def remove_root(f, a):
    g = [Q(0)] * (len(f)-1)
    for j in range(len(f)-1, 0, -1):
        g[j-1] = f[j] + (a*g[j] if j < len(g) else 0)
    assert -a*g[0] == f[0]
    return g


def known_pairs():
    """Factor F-G^2 for monic cubics with 0, 1 or 2 prescribed zeros."""
    F = [Q(1)]
    for a in D.T:
        F = times(F, [-a, 1])
    b = F[5]/2
    c = (F[4]-b*b)/2
    d = (F[3]-2*b*c)/2
    cubics = [((), [d, c, b, 1])]
    for i, a in enumerate(D.T):
        cubics.append(((i,), [-a*(c+a*(b+a)), c, b, 1]))
    for i,j in combinations(range(6), 2):
        a, t = D.T[i], D.T[j]
        cubics.append(((i,j), times(times([-a, 1], [-t, 1]), [b+a+t, 1])))
    for roots, G in cubics:
        R = [a-v for a,v in zip(F, times(G,G))]
        while R[-1] == 0:
            R.pop()
        for i in roots:
            R = remove_root(R, D.T[i])
        assert len(R) == 3
        k = 16 if len(roots) == 1 else 0
        for i in roots:
            k ^= [1,2,4,8,15,0][i]
        den = lcm(*(x.denominator for x in R))
        V = tuple(int(den*x) for x in reversed(R))
        content = gcd(*V)
        if D.dot(V, D.forms[5]) < 0:
            content = -content
        U = tuple(x//content for x in V)
        # Reconstruct the sextic directly from the three factors.
        expr = [Q(v*content, den) for v in reversed(U)]
        for i in roots:
            expr = times(expr, [-D.T[i], 1])
        assert F == [v+(expr[i] if i < len(expr) else 0)
                     for i,v in enumerate(times(G,G))]
        assert all(D.dot(U, f) for f in D.forms)
        assert not D.sq(U[1]*U[1]-4*U[0]*U[2])
        yield k, U


def location(U, B):
    den = D.det(B)
    numerators = [D.dot(U,D.cross(B[(j+1)%3], B[(j+2)%3])) for j in range(3)]
    assert all(t % den == 0 for t in numerators)
    r = tuple(t//den for t in numerators)
    assert U == tuple(D.dot(r, b) for b in zip(*B))
    return r


def curve_tests():
    pairs = list(known_pairs())
    passed = 0
    for k,U in pairs:
        matches = []
        for B,h,t in D.enumerate_cells(k):
            if all(D.sq(Q(D.dot(f,U),q)) for f,q in zip(D.forms,h)):
                location(U, B)
                B,h = S.refine(B,h)
                matches.append((B,h))
        assert len(matches) == 1, (k, len(matches))
        B,h = matches[0]
        r = location(U, B)
        Z = [[D.dot(f, b)//w for b in B] for f, w in zip(D.forms, h)]
        assert all(D.sq(D.dot(row,r)) for row in Z)
        for p,m in S.MODULI:
            assert S.split_test(U, h, p), (k,p)
            # Also exercise the full square tables on the small moduli.
            if m <= 19:
                assert tuple(t%m for t in r) in S.residues(B,h,Z,p,m)
            passed += 1
    print(len(pairs), "exact quadratic lifts,", passed, "local tests passed")


def sieve_tests(binary):
    rng = Random(86217)
    cases = 0
    for mods, prefix in [([16,3,5,7,11],1), ([16,9,5,11,7],2),
                         ([16,9,5,11,7,13],4), ([3,5,7,11],0)]:
        for X,Y,Z in [(0,0,0), (3,7,11), (4,32,31), (7,65,21), (1,1130,5)]:
            points = [(-X,-Y,-Z), (X,Y,Z), (0,0,0)]
            rules = []
            for m in mods:
                data = set(tuple(t%m for t in v) for v in points)
                data.update(t for t in product(range(m), repeat=3) if rng.random() < 0.18)
                rules.append((m,data))
            xy = [(m, set((x,y) for x,y,z in rows)) for m,rows in rules]
            pairs = [(x,y) for x in range(-X,X+1) for y in range(-Y,Y+1)
                     if all((x%m,y%m) in rows for m,rows in xy)]
            expected = [(x,y,z) for x,y in pairs for z in range(-Z,Z+1)
                        if all((x%m,y%m,z%m) in rows for m,rows in rules)]
            count, found = S.sieve(binary, [X,Y,Z], rules, prefix)
            assert count == len(pairs) and sorted(found) == expected
            cases += 1
    # More than four words in a progression of stride 7920. The sign of x
    # fixes all congruences, and the CRT product exceeds both side lengths.
    limits = (1, 1258123, 384058457)
    mods = [16,9,5,11,7,13,17,19,23,29]
    assert prod(mods) > 2*max(limits)
    points = [tuple(-t for t in limits), limits]
    rules = [(m, [tuple(t%m for t in v) for v in points]) for m in mods]
    count, found = S.sieve(binary, limits, rules, 4)
    assert count == 2 and sorted(found) == points
    count, found = S.sieve(binary, [3,20,13], [(16, [(0,0,0)]), (3, [])], 1)
    assert (count, found) == (0, [])
    print(cases, "direct comparisons, large signed endpoints and empty rule passed")


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    curve_tests()
    sieve_tests(Path(sys.argv[1]).resolve())


if __name__ == "__main__":
    main()
