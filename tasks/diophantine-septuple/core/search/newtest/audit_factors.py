"""Independent control-curve rank check with SageMath.

Run with SageMath's Python:
    python audit_factors.py bank.csv /path/to/core/search [--matrices]

The data file is the unmodified as_canonical.csv of the rStation 155
supplement. The search directory supplies rational relations on the
six cubic points, the extra points and a table of bounds. This script checks
the rational relations, constructs each model and uses reductions modulo 5
to obtain independent lower bounds. The table is used for comparison only.
The optional matrix printout includes the extra prime excluding 5-torsion.
The degree-four factors use the FIRST branch point as origin and the
coordinate 1/(X+1/a). Changing the origin to another rational branch
point changes each class by 2-torsion. For the degree-five factors we
use the original nonmonic equation. Quartic relations use the columns
0, failed endpoints in index order, remaining good entry. Labels give
one-based indices from the original seven entries.
"""

import csv
import hashlib
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations as cb
from math import isqrt, prod
from pathlib import Path

from sage.all import (
    GF,
    QQ,
    EllipticCurve,
    HyperellipticCurve,
    PolynomialRing,
    matrix,
    prime_range,
)

DIGEST = "042b247765b5ac8fcd700e229efe419acd5bd25630eec10cb53f4dc3c9451adc"
PRIMES = list(map(int, prime_range(11, 1000)))
ELL = 5
NUM = {p: [0] * p for p in PRIMES}
for p in PRIMES:
    for x in range(p):
        NUM[p][x * x % p] += 1


def square(t):
    return (
        t >= 0
        and isqrt(t.numerator * t.denominator) ** 2 == t.numerator * t.denominator
    )


def root(t):
    assert square(t)
    return Q(isqrt(t.numerator), isqrt(t.denominator))


def data(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == DIGEST
    with path.open(newline="") as f:
        for record in csv.DictReader(f):
            v = list(map(Q, record["entries_sorted"].split()))
            assert len(v) == len(set(v)) == 7 and 0 not in v
            (failed,) = [(x, y) for x, y in cb(v, 2) if not square(1 + x * y)]
            B = tuple(x for x in v if x not in failed)
            yield record["id"], B, (Q(0),) + failed, v


def cubic(S, points):
    # Compute the cubic by multiplying the affine factors, retaining its
    # leading coefficient rather than calculating its roots.
    if len(S) == 3:
        factors = [(1, b) for b in S]
        h = 1
    else:
        a = S[0]
        factors = [(b, 1 - b / a) for b in S[1:]]
        h = a
        points = [(1 / (x + 1 / a), y / (x + 1 / a) ** 2) for x, y in points]
    coeff = [h]
    for b, c in factors:
        coeff = [b * u + c * v for u, v in zip(coeff + [0], [0] + coeff)]
    d0, d1, d2, d3 = coeff
    assert d3 and all(
        y * y == sum(c * x**i for i, c in enumerate(coeff)) for x, y in points
    )
    return (d2, d3 * d1, d3 * d3 * d0), [(d3 * x, d3 * y) for x, y in points]


def reduce(t, p):
    return t.numerator * pow(t.denominator, -1, p) % p


def image(zero, n, points):
    # The Sylow group has order ELL. A row is defined up to nonzero scale.
    v = [(n // ELL) * P for P in points]
    assert all(ELL * P == zero for P in v)
    g = next((P for P in v if P != zero), None)
    if g is None:
        return None
    basis = [i * g for i in range(ELL)]
    return [basis.index(P) for P in v]


def at_prime(p, coeff, pts):
    if any(
        v.denominator % p == 0 for v in (*coeff, *(u for pair in pts for u in pair))
    ):
        return None
    F = GF(p)
    c = [reduce(u, p) for u in coeff]
    if len(c) == 3:
        a, b, d = c
        # The discriminant of the monic cubic must be a unit.
        if (
            a * a * b * b - 4 * b**3 - 4 * a**3 * d - 27 * d * d + 18 * a * b * d
        ) % p == 0:
            return None
        n = 1 + sum(NUM[p][(((x + a) * x + b) * x + d) % p] for x in range(p))
        if n % ELL or n % (ELL**2) == 0:
            return n, None
        G = EllipticCurve(F, [0, a, 0, b, d])
        assert n == G.cardinality()
    else:
        if len(set(c)) != 5 or 0 in c:
            return None
        X = PolynomialRing(F, "X").gen()
        f = prod((X * t + 1) for t in c)
        J = HyperellipticCurve(f).jacobian()
        n = int(J.cardinality())
        G = J(F)
    if n % ELL or n % (ELL**2) == 0:
        return n, None
    v = []
    for x, y in pts:
        x, y = reduce(x, p), reduce(y, p)
        if len(c) == 3:
            v.append(G(x, y))
        else:
            assert f(x) == F(y) ** 2
            v.append(G([X - x, X * 0 + y]))
    return n, image(G(0), n, v)


def model(S, B, T):
    args = T + tuple(x for x in B if x not in S)
    pts = [(x, root(prod(1 + t * x for t in S))) for x in args]
    assert all(y for _, y in pts)
    if len(S) == 5:
        return S, pts
    coeff, pts = cubic(S, pts)
    if len(S) == 3:
        # Match the order P,S,other two good entries,failed endpoints.
        a, b, c = S
        second = (Q(1), root((1 + a * b) * (1 + b * c) * (1 + a * c)))
        pts = [pts[0], second, *pts[3:], *pts[1:3]]
    a, b, d = coeff
    assert all(y * y == ((x + a) * x + b) * x + d for x, y in pts)
    return coeff, pts


def upper_bound(coeff, pts, record):
    # The columns of the rational relation matrix have the same ordering
    # as the points of the cubic model, including their ordinate signs.
    a, b, d = coeff
    G = EllipticCurve(QQ, [0, a, 0, b, d])
    points = [G(x, y) for x, y in pts]
    basis = record["basis"]
    for row in basis:
        assert len(row) == len(points)
        assert all(type(m) is int for m in row)
        assert sum((m * P for m, P in zip(row, points)), G(0)) == G(0)
    upper = len(points) - matrix(QQ, basis).rank()
    assert upper == record["rank"]
    return upper


def check(coeff, pts, upper):
    tor = None
    rows = []
    for p in PRIMES:
        result = at_prime(p, coeff, pts)
        if result is None:
            continue
        n, r = result
        if n % ELL and tor is None:
            tor = (p, n)
        if r and matrix(GF(ELL), [x[2] for x in rows] + [r]).rank() > len(rows):
            rows.append((p, n, r))
        if tor and len(rows) == upper:
            break
    assert tor and len(rows) <= upper
    return tor, rows


def linear_relation(coeff, pts, rows):
    """Test small lifts of the one-dimensional kernel on a quartic."""
    a, b, d = coeff
    G = EllipticCurve(QQ, [0, a, 0, b, d])
    points = [G(x, y) for x, y in pts]
    basis = matrix(GF(ELL), [r for _, _, r in rows]).right_kernel().basis()
    assert len(basis) == 1
    for m in range(1, ELL):
        rel = [(int(m * t) + ELL // 2) % ELL - ELL // 2 for t in basis[0]]
        A = sum((t * P for t, P in zip(rel, points)), G(0))
        # An even coefficient sum makes the relation independent of
        # the chosen rational branch point, since their difference
        # in Pic^0 is killed by 2.
        assert any(rel)
        if A == G(0) and sum(rel) % 2 == 0:
            return rel
    return None


def main(bank, search, matrices=False):
    raw = list(map(json.loads, (search / "relations.jsonl").read_text().splitlines()))
    entries = {(r["name"], r["triple"]): r for r in raw}
    records = list(
        map(json.loads, (search / "directions.jsonl").read_text().splitlines())
    )
    extra = {(r["name"], r["triple"]): r["extra"] for r in records}
    assert (
        len(raw) == 1840
        and len(records) == 448
        and len(entries) == 920
        and len(extra) == 448
        and sum(map(len, extra.values())) == 566
    )
    with (search / "newtest" / "rank-bounds.csv").open(newline="") as f:
        wanted = {r[0]: list(map(int, r[1:])) for r in list(csv.reader(f))[1:]}
    assert len(wanted) == 92
    hist = Counter()
    primes = set()
    totals = Counter()
    qrels = 0
    for name, B, T, v in data(bank):
        row = []
        for k in (3, 4, 5):
            for S in cb(B, k):
                coeff, pts = model(S, B, T)
                upper = len(pts)
                label = "".join(str(v.index(x) + 1) for x in S)
                if k == 3:
                    key = name, label
                    upper = upper_bound(coeff, pts, entries.pop(key))
                    a, b, d = coeff
                    for x, y in extra.pop(key, []):
                        x, y = Q(x), Q(y)
                        assert y * y == ((x + a) * x + b) * x + d
                        pts.append((x, y))
                        upper += 1
                tor, mat = check(coeff, pts, upper)
                rank = len(mat)
                row.append(rank)
                assert rank >= 3
                if matrices:
                    print("matrix", name, label, tor, mat)
                if rank != upper:
                    assert k == 4 and rank == 3
                    relation = linear_relation(coeff, pts, mat)
                    assert relation is not None
                    print("quartic relation", name, label, relation)
                    qrels += 1
                primes.update([tor[0]] + [x[0] for x in mat])
                hist[k, rank] += 1
                totals[name] += rank
        found = [sum(row[:10]), sum(row[10:15]), row[15], sum(row)]
        print(name, row, sum(row), flush=True)
        assert found == wanted.pop(name), (name, found)
    assert not entries and not extra and not wanted and len(totals) == 92
    assert qrels == 30 and min(totals.values()) == 63 and max(totals.values()) == 87
    print("quartic relations", qrels)
    print(
        "primes",
        min(primes),
        max(primes),
        "factors",
        sorted(hist.items()),
        "totals",
        sorted(Counter(totals.values()).items()),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    if len(sys.argv) not in [3, 4] or (
        len(sys.argv) == 4 and sys.argv[3] != "--matrices"
    ):
        raise SystemExit(
            "Pass bank.csv, the search directory and optionally --matrices"
        )
    main(Path(sys.argv[1]), Path(sys.argv[2]), len(sys.argv) == 4)
