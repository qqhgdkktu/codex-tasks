"""Print good reduction certificates for the three marked Jacobian classes.
Supply bank.csv as the only argument. Requires SageMath.
"""

import csv
import hashlib
import json
import sys
from itertools import combinations
from math import prod
from pathlib import Path

from calibration import DIGEST, Q, rt, sq
from sage.all import GF, HyperellipticCurve, Matrix, PolynomialRing, prime_range


def data(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == DIGEST
    for row in csv.DictReader(path.open()):
        a = tuple(map(Q, row["entries_sorted"].split()))
        (f,) = [
            set(e) for e in combinations(range(7), 2) if not sq(1 + a[e[0]] * a[e[1]])
        ]
        ends = [a[i] for i in sorted(f)]
        b = tuple(a[i] for i in sorted(set(range(7)) - f))
        assert len(set(a)) == 7 and 0 not in a and len(b) == 5
        c = prod(b)
        roots = [c / t for t in b]
        pts = [(x * c, c * c * prod(rt(1 + x * t) for t in b)) for x in [Q(0)] + ends]
        yield row["id"], roots, pts


def reduce(roots, pts, p):
    if any(not x.denominator % p for x in roots + [x for P in pts for x in P]):
        return

    def red(q):
        return (q.numerator * pow(q.denominator, -1, p)) % p

    d = [red(q) for q in roots]
    if len(set(d)) != 5 or 0 in d:
        return
    F = GF(p)
    X = PolynomialRing(F, "X").gen()
    f = prod(X + i for i in d)
    C = HyperellipticCurve(f)
    J = C.jacobian()
    G = J(F)
    n = int(J.cardinality())
    if n % 3 or not n % 9:
        return n, None
    v = []
    for x, y in pts:
        i = red(x)
        j = red(y)
        assert f(i) == F(j) ** 2
        D = (n // 3) * G([X - i, X * 0 + j])
        assert 3 * D == G(0)
        v.append(D)
    if all(D == G(0) for D in v):
        return n, [0, 0, 0]
    g = next(D for D in v if D != G(0))
    assert all(D == G(0) or D == g or D == -g for D in v)
    return n, [0 if D == G(0) else 1 if D == g else -1 for D in v]


def certify(name, roots, pts):
    mat = []
    res = []
    tors = None
    for p in map(int, prime_range(7, 432)):
        z = reduce(roots, pts, p)
        if z is None:
            continue
        n, v = z
        if n % 3 and not tors:
            tors = [p, n]
        if v and Matrix(GF(3), mat + [v]).rank() > len(mat):
            mat.append(v)
            res.append([p, n, v])
        if len(mat) == 3 and tors:
            break
    assert tors and len(res) == 3
    return [name, tors, res]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    bank = list(data(Path(sys.argv[1])))
    assert len(bank) == len({t[0] for t in bank}) == 92
    for name, roots, pts in bank:
        print(json.dumps(certify(name, roots, pts)), flush=True)
