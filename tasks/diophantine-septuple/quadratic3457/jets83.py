"""Audit modulo 83. Input: Flynn's B table via kummer.py, mu.json, and the sextuple."""

import csv
import json
import math
import sys
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

ac = Path(sys.argv[1])
sys.path.insert(0, str(ac))
import kummer as k

if not __debug__:
    raise RuntimeError("Enable assertions.")
p = 83
m = p * p
with Path(sys.argv[2]).open(newline="") as stream:
    T = tuple(map(Q, next(csv.reader(stream))[1].split()))


def rt(q):
    r = Q(math.isqrt(q.numerator), math.isqrt(q.denominator))
    assert r * r == q
    return r


V = Q(k.rs[4] - k.rs[2]) / (1 / T[2] - 1 / T[4])
U = k.rs[4] + V / T[4]
L = rt(V**5 / math.prod(T[:5]))
assert all(U - V / t == r for r, t in zip(k.rs, T))
assert all(t.denominator == 1 for t in (V, U, L))
V, U, L = map(int, (V, U, L))
y = rt(math.prod(1 + t * T[5] for t in T[:5]))
w = U + V * T[5]
W = U + w
R = U * w
f = k.f
b = sum(f[j] * (2 if j % 2 == 0 else W) * R ** (j // 2) for j in range(6))


def prim(a):
    d = math.lcm(*(x.denominator for x in a))
    vals = [int(d * x) for x in a]
    g = math.gcd(*vals)
    return tuple(x // g for x in vals)


def theta(x):
    return (0, 1, x, x * x)


def pair(sign):
    return (1, W, R, (b - sign * 2 * L**2 * y) / (U - w) ** 2)


def red(x):
    return x.numerator * pow(x.denominator, -1, m) % m


def log(x):
    u = red(x)
    assert u % p
    return ((pow(u, 1 - p, m) - 1) // p) % p


class Jet:
    # First-order polynomials at x=0, over Z / 83^2.
    def __init__(self, a, b=0):
        self.a, self.b = a % m, b % m

    def __add__(self, x):
        if isinstance(x, int):
            return Jet(self.a + x, self.b)
        return Jet(self.a + x.a, self.b + x.b)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.a, -self.b)

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return (-self) + x

    def __mul__(self, x):
        if isinstance(x, int):
            return Jet(self.a * x, self.b * x)
        return Jet(self.a * x.a, self.b * x.a + self.a * x.b)

    __rmul__ = __mul__

    def __pow__(self, n):
        return (
            Jet(pow(self.a, n, m), n * pow(self.a, n - 1, m) * self.b) if n else Jet(1)
        )


def jacobian(k0, n):
    # Reconstruct every doubling from B(v,v) with the identity as difference.
    # This never invokes Flynn's separate duplication table.
    q = next(i for i, t in enumerate(k0) if t.a % p)
    v = k0[q] ** -1
    e = tuple(Jet(int(j == 3)) for j in range(4))

    def diff(A, D, index, unit, other):
        pairs = tuple(k.evaluate(k.B[index, i], A + D) for i in range(4))
        diag = pairs[index] * unit
        return tuple((2 * bi - diag * t) * unit for bi, t in zip(pairs, other))

    a, b = e, k0
    for bit in bin(n)[2:]:
        c = diff(a, b, q, v, k0)
        if bit == "0":
            a, b = diff(a, a, 3, Jet(1), e), c
        else:
            a, b = c, diff(b, b, 3, Jet(1), e)
    assert all(t.a == 0 for t in a[:3]) and a[3].a % p
    scale = pow(n, -2, p)
    return (
        log(a[3].a) * scale % p,
        a[3].b * pow(a[3].a, -1, p) * scale % p,
        [z.a for z in b],
    )


def elliptic(n):
    # Weierstrass division polynomials, with X as the affine coordinate.
    A, B, C = 601, -4469256, 2857971600
    b2, b4, b6, b8 = 4 * A, 2 * B, 4 * C, 4 * A * C - B * B
    x = Jet(0, 1485)
    y = Jet(53460, 1485 * B * pow(2 * 53460, -1, m))
    assert ((y * y) - (x**3 + A * x**2 + B * x + C)).b == 0

    @lru_cache(None)
    def psi(k):
        if k == 0:
            return Jet(0)
        if k == 1:
            return Jet(1)
        if k == 2:
            return 2 * y
        if k == 3:
            return 3 * x**4 + b2 * x**3 + 3 * b4 * x**2 + 3 * b6 * x + b8
        if k == 4:
            return (
                2
                * y
                * (
                    2 * x**6
                    + b2 * x**5
                    + 5 * b4 * x**4
                    + 10 * b6 * x**3
                    + 10 * b8 * x**2
                    + (b2 * b8 - b4 * b6) * x
                    + b4 * b8
                    - b6 * b6
                )
            )
        j = k // 2
        if k % 2:
            return psi(j + 2) * psi(j) ** 3 - psi(j - 1) * psi(j + 1) ** 3
        return (
            psi(j)
            * ((2 * y) ** -1)
            * (psi(j + 2) * psi(j - 1) ** 2 - psi(j - 2) * psi(j + 1) ** 2)
        )

    def phi(k):
        return x * psi(k) ** 2 - psi(k + 1) * psi(k - 1)

    assert (psi(n) ** 2).a == 0
    u = phi(n)
    return (
        log(u.a) * pow(n, -2, p) % p,
        u.b * pow(u.a * n * n, -1, p) % p,
        (phi(n + 1) * psi(n + 1) ** -2).a,
    )


mu = json.loads((ac / "mu.json").read_text())


def corr(name):
    return sum(log(int(l)) * red(Q(r)) for l, r in mu[name].items()) % p


def main(n=746, e=42):
    h = []
    logs = []
    for name, q in zip(
        ["D0", "D1", "D0+D1", "D0-D1"], [theta(U), theta(w), pair(1), pair(-1)]
    ):
        lift = tuple(Jet(t) for t in prim(q))
        if name == "D0":
            lift = tuple(Jet(t, der) for t, der in zip(q, (0, 0, V, 2 * U * V)))
        a, s, b = jacobian(lift, n)
        if name == "D0":
            js = s
        h.append((a - corr(name)) % p)
        if name in ("D0", "D1"):
            X = red(q[2])
            Y = L if name == "D0" else red(L * y)
            t = (b[2] * pow(b[1], -1, m) - X) % m
            u = (b[3] * pow(b[1], -1, m) - X * X) % m
            assert not b[0] and t % p == u % p == 0
            d1 = t // p * pow(Y * n, -1, p) % p
            d2 = ((u - X * t) % m) // p * pow(Y * n, -1, p) % p
            logs.append(
                (L * d1 * pow(V, -1, p) % p, L * (d2 - U * d1) * pow(V, -2, p) % p)
            )
    a, es, x1 = elliptic(e)
    assert x1 % p == 0
    elog = x1 // p * pow(53460 * e, -1, p) % p
    he = (a - corr("E")) % p
    (c0, d0), (c1, d1) = logs
    det = (c0 * d1 - c1 * d0) % p
    a = d1 * pow(det, -1, p) % p
    b = -d0 * pow(det, -1, p) % p
    c = pow(36 * elog, -1, p)
    jg = (2 * a * h[0] + b * (h[2] - h[0] - h[1])) % p
    eg = 2 * c * he % p
    print("n,m", n, e, "heights", h, he, "logs/p", logs, elog, "coeff", a, b, c)
    print(
        "global",
        jg,
        eg,
        "dual-number derivative",
        js,
        es,
        "obstruction",
        (jg - 2 * eg - js + 2 * es) % p,
    )
    assert h == [3, 0, 79, 10] and he == 1
    assert (jg, eg, js, es) == (57, 59, 27, 27)


if __name__ == "__main__":
    for r in (1, 2, 3, 8):
        main(746 * r, 42 * r)
