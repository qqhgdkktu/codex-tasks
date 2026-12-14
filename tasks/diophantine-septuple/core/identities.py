"""Symbolic verification of the congruences, over Z, not samples.
Run using SageMath's Python with assertions enabled.
"""

from itertools import combinations
from math import prod

from sage.all import ZZ, LaurentPolynomialRing

if not __debug__:
    raise SystemExit("Run without -O")
F = LaurentPolynomialRing(ZZ, names="q,i,j,l,s,r,u,v,w,U,X,Y,Z")
q, i, j, l, s, r, u, v, w, U, X, Y, Z = F.gens()


def e(t, k):
    return sum(prod(a) for a in combinations(t, k))


def R(*t):
    return (e(t, 1) - e(t, 5)) ** 2 - 4 * (1 + e(t, 2) + e(t, 4))


def H(*t):
    return e(t, 1) * (1 + e(t, 4)) + 2 * e(t, 3)


def multiple(f, n):
    """The difference has no power of q below n."""
    assert all(t[0] >= n for t in f.dict())


def mod9(f):
    """q, X, Y vanish modulo 3."""
    for t, c in f.dict().items():
        assert min(t) >= 0
        assert t[0] + tuple(t)[-3] + tuple(t)[-2] + c.valuation(3) >= 2


A = 1 / q
P, Q, L = A + i, A + j, A + l
for small in [(q * X,), (q * X, q * Y)]:
    expected = -3 - 2 * q * (i + j + l) - 4 * sum(small) / q
    mod9(q**2 * R(P, Q, L, *small) - expected)
multiple(q**2 * R(P, Q, L, q**2 * Z) + 3, 1)
print("Separated four-pole expansions and the order-one condition verified")

B, C, D = A + q * r, A + q * s, A + q * l
x, y, z = -q + q**3 * v, -q + q**3 * w, q**2 * Z
G = (A + B - 2 * (D + x + z) - 4 * D * x * z) / q
f = R(C, D, y, z) / q**2
g = R(A, B, y, z) / q**2
multiple(R(A, B, x, y) / q**2 - r**2, 1)
multiple(G - (r - 2 * l + 2), 1)
multiple((f - g) - ((s - l) ** 2 - r**2 + 2 * (s + l - r)), 1)
rhs = (
    3
    - r**2
    + s**2
    + (l - 1) ** 2
    - 2 * s * (l - 1)
    + 6 * (l - 1)
    - 3 * r
    + 2 * q * Z * (s + l - r - 1)
)
multiple(f - g - G - rhs, 2)
print("Mixed four-pole congruences and final residue 3 mod 9 verified")

x, y, z = -q + q**2 * u, -q + q**2 * v, q * w
base = (i - j) ** 2
multiple(R(P, Q, x, U) - base - U * (2 * i + 2 * j - 4 * u + U), 1)
multiple(
    R(P, Q, x, U, z) - base - (1 + w) * U * (2 * i + 2 * j - 4 * u + (1 + w) * U), 1
)
multiple(H(P, Q, x, y), 0)
multiple(1 - P * Q * x * y, 0)
assert (
    R(P, Q, x, y, z)
    == R(P, Q, x, y) + (1 - P * Q * x * y) ** 2 * z**2 - 2 * H(P, Q, x, y) * z
)
print("Three-pole expansions and integrality of H and K verified")
