"""Verify the genus-two certificate with polynomial arithmetic in GF(p)[t].

No Jacobian implementation or point-counting routine is called. The order
comes from counts over F_p and F_(p^2); the group operations use explicit
Cantor composition and reduction. Run with SageMath's Python.
"""

import csv
import hashlib
import json
import sys
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, prod
from pathlib import Path

from sage.all import GF, PolynomialRing

DIGEST = "042b247765b5ac8fcd700e229efe419acd5bd25630eec10cb53f4dc3c9451adc"


def root(q):
    if q < 0:
        return None
    r = Q(isqrt(q.numerator), isqrt(q.denominator))
    return r if r * r == q else None


def entries(row):
    a = tuple(map(Q, row["entries_sorted"].split()))
    assert len(a) == len(set(a)) == 7 and 0 not in a
    (pair,) = [(x, y) for x, y in combinations(a, 2) if root(1 + x * y) is None]
    b = tuple(x for x in a if x not in pair)
    c = prod(b)
    # The real nonnegative root of the product agrees with the product
    # of nonnegative roots since all individual rational squares exist.
    points = [(c * x, c * c * root(prod(1 + x * k for k in b))) for x in (Q(0),) + pair]
    d = [c / k for k in b]
    assert all(y and y * y == prod(x + t for t in d) for x, y in points)
    return d, points


def order(p, d):
    # The quadratic character over F_{p^2} is the character of the norm.
    chi = [-1] * p
    for i in range(1, p):
        chi[(i * i) % p] = 1
    chi[0] = 0
    m = chi.index(-1)
    n1 = p + 1 + sum(chi[prod(x + b for b in d) % p] for x in range(p))
    n2 = p * p + 1
    norms = [(m * y * y) % p for y in range((p + 1) // 2)]
    for x in range(p):
        a, b, c, e, h = [(x + t) ** 2 % p for t in d]
        n2 += chi[a * b * c * e * h % p]
        n2 += 2 * sum(
            chi[(a - t) * (b - t) * (c - t) * (e - t) * (h - t) % p] for t in norms[1:]
        )
    assert (n1 * n1 + n2) % 2 == 0
    return (n1 * n1 + n2) // 2 - p


def verify_row(d, points, p, n, expected=None):
    assert 5 <= p <= 431 and all(p % q for q in range(2, isqrt(p) + 1))

    def reduce(x):
        return x.numerator * pow(x.denominator, -1, p) % p

    ds = [reduce(x) for x in d]
    assert len(set(ds)) == 5 and all(ds)
    assert n == order(p, ds)
    if expected is None:
        assert n % 3
        return
    assert n % 3 == 0 and n % 9
    R = PolynomialRing(GF(p), "t")
    t = R.gen()
    f = prod(t + b for b in ds)
    zero = (R.one(), R.zero())

    def quotient(a, b):
        q, r = a.quo_rem(b)
        assert not r
        return q

    def add(P, Q):
        if P == zero:
            return Q
        if Q == zero:
            return P
        u, v = P
        h, k = Q
        g, r, s = u.xgcd(h)
        e, b, a = g.xgcd(v + k)
        U = quotient(u * h, e * e).monic()
        V = quotient(b * (r * u * k + s * h * v) + a * (v * k + f), e) % U
        assert not (V * V - f) % U
        while U.degree() > 2:
            U = quotient(f - V * V, U).monic()
            V = (-V) % U
        assert V.degree() < U.degree() and not (V * V - f) % U
        return U, V

    def times(D, n):
        Q = zero
        while n:
            if n & 1:
                Q = add(Q, D)
            n //= 2
            if n:
                D = add(D, D)
        return Q

    images = []
    for x, y in points:
        r, s = reduce(x), reduce(y)
        assert f(r) == R.base_ring()(s * s)
        A = times((t - r, R(s)), n // 3)
        assert times(A, 3) == zero
        images.append(A)
    g = next(A for A in images if A != zero)
    h = add(g, g)
    assert all(D in (zero, g, h) for D in images)
    assert expected == [0 if D == zero else (1 if D == g else -1) for D in images]


def replay(path, certificate):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == DIGEST
    with path.open(newline="") as f:
        bank = list(csv.DictReader(f))
    cert = list(map(json.loads, certificate.read_text().splitlines()))
    assert len(bank) == len(cert) == len({r["id"] for r in bank}) == 92
    primes = set()
    for rec, (name, torsion, rows) in zip(bank, cert):
        assert name == rec["id"] and len(rows) == 3
        d, points = entries(rec)
        verify_row(d, points, *torsion)
        for p, n, expected in rows:
            verify_row(d, points, p, n, expected)
            primes.add(p)
        (a, b, c), (e, g, h), (i, j, k) = [r[2] for r in rows]
        det = a * (g * k - h * j) - b * (e * k - h * i) + c * (e * j - g * i)
        assert det % 3
    print(len(cert), "rows checked by direct counts and polynomial arithmetic")
    print(
        "Nonzero determinants modulo 3 on all 92 rows. Reduction primes up to",
        max(primes),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    replay(*map(Path, sys.argv[1:]))
