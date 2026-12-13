"""Recompute the AS086 threshold and projection using Sage's curve operations.

No other scripts or data are required. Run with SageMath's Python.
The inputs are the seven entries of AS086 in the rStation 155 supplement.
"""

from itertools import combinations as cb
from itertools import product
from math import gcd, prod

from sage.all import GF, QQ, EllipticCurve, matrix

if not __debug__:
    raise SystemExit("Run without -O")

values = list(
    map(
        QQ,
        (
            "-2175/1888",
            "-1568/1475",
            "-9381/39200",
            "935725899/2212455200",
            "373559400/514492331",
            "215291/264992",
            "961248/1107371",
        ),
    )
)
a, b, c = values[:3]
k = a * b * c
roots = [a * b, b * c, c * a]
E = EllipticCurve(QQ, [0, sum(roots), 0, k * (a + b + c), k * k])
P = E(0, k)
S = E(1, prod(1 + y for y in roots).sqrt())


def point(z):
    return E(k * z, k * prod((1 + y * z).sqrt() for y in values[:3]))


def seeds(H):
    result = {}
    for h in range(1, H + 1):
        # The top, left and right sides of the height box with n > 0.
        for m, n in [(j, h) for j in range(-h, h + 1)] + [
            (s * h, j) for s in (-1, 1) for j in range(1, h)
        ]:
            if gcd(m, n) != 1:
                continue
            t = QQ(m) / n
            if b == a * t**2:
                continue
            r = (2 * a * t - b - a * t * t) / (b - a * t * t)
            z = (r * r - 1) / a
            if z != 0 and z not in values[:3] and (1 + c * z).is_square():
                assert (1 + b * z).is_square()
                result.setdefault(z, t)
    return result


seed = seeds(176)
assert list(seed.values()) == list(
    map(QQ, ("28/45", "48/29", "-56/87", "112/115", "128/145", "152/17", "-176/147"))
)
assert not set(seed) & set(values[3:])
print("extension slopes", list(seed.values()))
U = [point(z) for z in seed]
assert U[4] == S + U[0] and U[3] == P + S and U[2] == P + U[0] + U[1]
pts = [P, S, U[0], U[1], U[5], point(values[-1])]
M = []
for p in [23, 43, 73, 101, 113, 127, 131]:
    C = E.change_ring(GF(p))
    n = C.cardinality()
    print("p", p, "N", n)
    if p == 23:
        assert n % 3
        continue
    assert n % 3 == 0 and n % 9
    row = []
    for A in pts:
        Z = (n // 3) * C(A)
        row.append(0 if Z.is_zero() else (1 if 2 * int(Z[1]) < p else -1))
    M.append(row)
print(matrix(M), "determinant", matrix(M).det())
assert matrix(M).det() == -2
X = {}
words = 0
for i, j, h in cb(range(7), 3):
    for s, t in product([-1, 1], repeat=2):
        words += 1
        Q = U[i] + s * U[j] + t * U[h]
        if Q.is_zero():
            continue
        x = Q[0] / k
        if (
            x
            and x not in values[:3]
            and all((1 + x * y).is_square() for y in values[:3])
        ):
            X.setdefault(x, []).append((i + 1, s * (j + 1), t * (h + 1)))
print("outputs", [(z, X[z]) for z in values[3:]])
A = {frozenset([x, y]) for x, y in cb(X, 2) if (1 + x * y).is_square()}
T = [f for f in cb(X, 3) if all(frozenset(p) in A for p in cb(f, 2))]
assert set().union(*T) == set(values[3:])
failed = [1 + x * y for x, y in cb(values, 2) if not (1 + x * y).is_square()]
assert (words, len(X), len(A), len(T)) == (140, 136, 59, 2)
assert failed == [QQ("787736292880009/586282928358400")]
print(
    "words",
    words,
    "extenders",
    len(X),
    "edges",
    len(A),
    "triangles",
    len(T),
    "failed radicand",
    failed[0],
)
