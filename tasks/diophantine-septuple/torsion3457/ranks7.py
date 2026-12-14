"""Independent elliptic rank lower bounds by reduction modulo 7.

Run with cypari2 (included with SageMath's Python) beside S3457.csv.
Only the CSV is shared with the reduction modulo 5. All 35 elliptic
curves have full rational two-torsion, hence no rational seven-torsion
by Mazur's theorem. For each curve the rows are homomorphisms from
E(Q)/7E(Q) into F_7, evaluated on the displayed construction of points.
The row rank is therefore a lower bound for the Mordell-Weil rank.
"""
import csv
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, prod
from pathlib import Path
from cypari2 import Pari

if not __debug__:
    raise RuntimeError("Enable assertions")

with Path(__file__).with_name("S3457.csv").open(newline="") as stream:
    row, = csv.reader(stream)
    assert row[0] == "S3457"
    T = tuple(map(Q, row[1].split()))
assert len(T) == 6 and len(set(T)) == 6 and 0 not in T

g = Pari()
ell = 7
primes = list(map(int, g.primes([13, 1900])))


def lower_bound(I):
    t = T[I[0]] if len(I) == 4 else Q(0)
    f = [T[i] - t for i in I[-3:]]
    d = prod(f)
    e = [d/t0 for t0 in f]
    assert len(set(e)) == 3 and prod(e) == d*d
    E = g.ellinit([0, sum(e), 0, sum(i*j for i, j in combinations(e, 2)), d*d])
    pts = []
    for z in [Q(0)] + [v for i, v in enumerate(T) if i not in I]:
        x = d*z/(1 + t*z)
        y2 = prod(x+r for r in e)
        y = Q(isqrt(y2.numerator), isqrt(y2.denominator))
        assert y*y == y2 and E.ellisoncurve([x, y])
        pts.append([x, y])
    rows = []
    support = []
    coords = e + [v for P in pts for v in P]
    for p in primes:
        if E.disc().valuation(p) or any(t.denominator % p == 0 for t in coords):
            continue
        ep = g.ellinit(E, p)
        m = int(g.ellcard(ep))
        if m % ell or m % (ell*ell) == 0:
            continue
        w = [ep.ellmul(P, m//ell) for P in pts]
        U = next((v for v in w if v != [0]), None)
        if U is None:
            continue
        assert ep.ellmul(U, ell) == [0]
        table = [ep.ellmul(U, n) for n in range(ell)]
        row = [table.index(v) for v in w]
        test = rows + [row]
        rank = int(g.matrix(len(test), len(pts), sum(test, [])).Mod(ell).matrank())
        if rank > len(rows):
            rows.append(row)
            support.append(p)
        if rank == len(pts):
            break
    print("elliptic quotient", I, "rank at least", len(rows), "witness primes", support)
    return len(rows)


def main():
    bounds = {I: lower_bound(I) for h in (3, 4) for I in combinations(range(6), h)}
    assert Counter((len(I), v) for I, v in bounds.items()) == {
        (3, 1): 1, (3, 3): 9, (3, 4): 10, (4, 2): 3, (4, 3): 12}
    for h, expected in [(4, {12: 3, 17: 9, 19: 3}), (5, {44: 3, 52: 3}), (6, {110: 1})]:
        hist = Counter(sum(v for J, v in bounds.items() if set(J) <= set(I))
                       for I in combinations(range(6), h))
        assert hist == expected
        print("elliptic contribution at size", h, dict(hist))


if __name__ == "__main__":
    main()

