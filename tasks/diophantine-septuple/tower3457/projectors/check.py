"""Verify every global projector coefficient over E by exact arithmetic.
Usage: python check.py PATH_TO_TASK_ROOT 47-0.zip
Requires gmpy2. Sage is not imported.
"""

from pathlib import Path
from math import isqrt, prod
import sys
import json
from zipfile import ZipFile
from gmpy2 import mpz, mpq, lcm

if not __debug__:
    raise SystemExit("Enable assertions")

ZERO = mpz(0), mpz(0)
ONE = mpz(1), mpz(0)


def pair(z):
    assert len(z) == 2
    return tuple(map(mpq, z))


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def scale(x, t):
    return x[0] * t, x[1] * t


class Algebra:
    """E over K, with an integral radical basis and a shared denominator."""

    def __init__(self, k, rad):
        self.k = mpz(k)
        self.rad = [ONE]
        self.integral = [ONE]
        self.den = [mpz(1)]
        for a in rad:
            d = lcm(a[0].denominator, a[1].denominator)
            b = tuple(mpz(t * d * d) for t in a)
            self.rad += [self.kmul(v, a) for v in self.rad]
            self.integral += [self.kmul(v, b) for v in self.integral]
            self.den += [v * d for v in self.den]

    def kmul(self, x, y):
        return x[0] * y[0] + self.k * x[1] * y[1], x[1] * y[0] + x[0] * y[1]

    def element(self, terms):
        L = mpz(1)
        for mask, z in terms.items():
            assert 0 <= mask < 16
            for t in z:
                L = lcm(L, t.denominator * self.den[mask])
        V = [ZERO] * 16
        for mask, z in terms.items():
            V[mask] = tuple(
                t.numerator * (L // (t.denominator * self.den[mask])) for t in z
            )
        return V, L

    def times(self, X, Y):
        A, a = X
        B, b = Y
        V = [ZERO] * 16
        for s, x in enumerate(A):
            if x == ZERO:
                continue
            for t, y in enumerate(B):
                if y == ZERO:
                    continue
                q = self.kmul(x, y)
                if s & t:
                    q = self.kmul(q, self.integral[s & t])
                V[s ^ t] = add(V[s ^ t], q)
        return V, a * b

    def product(self, terms):
        assert terms
        if len(terms) == 1:
            return terms[0]
        n = len(terms) // 2
        return self.times(self.product(terms[:n]), self.product(terms[n:]))

    def norm_factor(self, rec, ds):
        M, N, P, *coords = rec
        assert 0 <= M < 16 and 0 < N < 16 and 0 <= P < 16
        A, B, C, D = map(pair, coords)
        if not M:
            assert B == D == ZERO
        delta = prod(d for j, d in enumerate(ds) if N >> j & 1)
        b = scale(self.rad[P], delta)

        def square(u, v):
            x = add(self.kmul(u, u), self.kmul(self.rad[M], self.kmul(v, v)))
            y = scale(self.kmul(u, v), 2)
            return x, y

        L = square(A, B)
        R = square(C, D)
        x, y = [add(u, scale(self.kmul(b, v), -1)) for u, v in zip(L, R)]
        assert x != ZERO or y != ZERO
        return N, self.element({0: x, M: y} if M else {0: x})

    def equal(self, X, Y):
        U, u = X
        V, v = Y
        return all(scale(a, v) == scale(b, u) for a, b in zip(U, V))


def run(root, archive):
    with ZipFile(archive) as z:
        data = json.loads(z.read("projector.json"))
    m, i = data["m"], data["i"]
    assert m in (47, 50, 38, 34, 37, 43, 42) and i in range(4)
    l = int(m not in (47, 50, 38))
    cert = json.loads(
        (root / "unbounded/genus2/certificates/fast_cert.json").read_text()
    )
    src = json.loads((root / "rank3457/quadratic/twistpt.json").read_text())[l]
    W = list(map(mpz, cert["curve"]["quintic_roots"]))
    sel = cert["selmer"]

    def radical(j):
        n = prod(int(b["coords"][j]) for r, b in enumerate(sel["basis"]) if m >> r & 1)
        assert n
        t = -1 if n < 0 else 1
        for p in map(int, sel["support"]):
            while n % p == 0:
                n //= p
                t = t // p if t % p == 0 else t * p
        assert isqrt(abs(n)) ** 2 == abs(n)
        return scale(pair(src["alpha"][j]), t)

    E = Algebra(src["d"], [radical(j) for j in range(4)])
    with ZipFile(root / "sixteen3457/data/models.zip") as z:
        model = json.loads(z.read(f"{m}.json"))

    def elt(R):
        assert len(R) == 16
        return E.element({s: pair(z) for s, z in enumerate(R)})

    alpha = list(map(elt, model))
    assert len(alpha) == 4
    alpha.append(E.product(alpha))
    J = [j for j in range(5) if i != j]
    ds = [W[i] - W[j] for j in J]
    factors = [E.norm_factor(r, ds) for r in data["factors"]]
    assert len(data["roots"]) == 4
    for bit, j in enumerate(J):
        r = elt(data["roots"][bit])
        assert any(z != ZERO for z in r[0])
        factors_j = [z for mask, z in factors if mask >> bit & 1]
        rhs = E.product([alpha[i], alpha[j], *factors_j])
        assert E.equal(E.times(r, r), rhs), (m, i, j)
        print(m, i, j, len(factors_j), "factors and exact square verified", flush=True)
    print(m, i, len(factors), "norm factors and all four square identities verified")


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
