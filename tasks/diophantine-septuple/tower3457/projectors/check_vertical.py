"""Check vertical corrections for a projector using 2 by n integer lattices.
Usage: python check_vertical.py TASK_ROOT PROJECTOR.zip CORRECTIONS.json
Requires gmpy2. Run the separate projector checker on the same input.
"""

from itertools import combinations
from pathlib import Path
from math import prod
from zipfile import ZipFile
from gmpy2 import mpz, mpq, isqrt, is_square, gcd, gcdext, lcm
import sys
import json

if not __debug__:
    raise SystemExit("Enable assertions")


def pair(z):
    assert len(z) == 2
    return tuple(map(mpq, z))


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def scale(x, t):
    return x[0] * t, x[1] * t


def sub(x, y):
    return x[0] - y[0], x[1] - y[1]


class Field:
    def __init__(self, k, support):
        self.k = mpz(k)
        self.S = mpz(prod(support))

    def strip(self, x):
        x = abs(x)
        assert x
        h = gcd(x, self.S)
        while h > 1:
            x //= h
            h = gcd(x, h)
        return x

    def mul(self, x, y):
        return x[0] * y[0] + self.k * x[1] * y[1], x[1] * y[0] + x[0] * y[1]

    def ideal(self, z):
        x, y = z
        return self.lattice([z, (self.k * y, x)])

    def lattice(self, cols):
        # For a K-ideal, the gcd of the second coordinates equals
        # the content. The gcd of the 2-row minors is the index.
        L = mpz(1)
        for x, y in cols:
            L = lcm(L, lcm(x.denominator, y.denominator))
        A = [
            (x.numerator * (L // x.denominator), y.numerator * (L // y.denominator))
            for x, y in cols
        ]
        m, f = mpz(0), mpz(0)
        for x, y in A:
            m, u, v = gcdext(m, y)
            f = u * f + v * x
        det = mpz(0)
        for (x, y), (a, b) in combinations(A, 2):
            det = gcd(det, x * b - y * a)
        assert m > 0 and det > 0 and not det % (m * m) and not f % m
        n = det // (m * m)
        f //= m
        assert not (f * f - self.k) % n
        return Ideal(self, mpq(self.strip(m), self.strip(L)), self.strip(n), f)


class Ideal:
    def __init__(self, K, m, n, f):
        self.K = K
        self.m = m
        self.n = n
        self.f = f % n
        assert n > 0 and m > 0 and not (self.f * self.f - K.k) % n

    def basis(self):
        return [(self.m * self.n, mpq(0)), (self.m * self.f, self.m)]

    def __add__(self, B):
        return self.K.lattice(self.basis() + B.basis())

    def __mul__(self, B):
        return self.K.lattice(
            [self.K.mul(x, y) for x in self.basis() for y in B.basis()]
        )

    def root(self):
        assert (
            is_square(self.m.numerator)
            and is_square(self.m.denominator)
            and is_square(self.n)
        )
        return Ideal(
            self.K,
            mpq(isqrt(self.m.numerator), isqrt(self.m.denominator)),
            isqrt(self.n),
            self.f,
        )


def verify_factor(K, rad, ds, rec, z):
    M, N, P, *coords = rec
    assert 0 <= M < 16 and 0 < N < 16 and 0 <= P < 16
    A, B, C, D = map(pair, coords)
    V = tuple(map(pair, z))
    assert len(V) == 2
    b = scale(rad[P], prod(d for j, d in enumerate(ds) if N >> j & 1))
    I = K.ideal
    M2 = I(b).root()
    k = K.mul
    odd = N.bit_count() % 2
    if not M:
        assert not any(B) and not any(D) and not any(V[1])
        lam = sub(k(A, A), k(b, k(C, C)))
        H = I(lam).root()
        J = I(V[0]) * (I(A) + M2 * I(C))
        (J * H if odd else J).root()
        return
    a = rad[M]
    A2 = I(a).root()

    def fmul(X, Y):
        return add(k(X[0], Y[0]), k(a, k(X[1], Y[1]))), add(
            k(X[1], Y[0]), k(X[0], Y[1])
        )

    def fnorm(X):
        return sub(k(X[0], X[0]), k(a, k(X[1], X[1])))

    def proj(X):
        if not any(X[0]):
            return A2 * I(X[1])
        if not any(X[1]):
            return I(X[0])
        return I(X[0]) + A2 * I(X[1])

    X = A, B
    Y = C, D
    mu = fmul(X, X)
    nu = fmul(Y, Y)
    lam = tuple(sub(h, k(b, t)) for h, t in zip(mu, nu))
    proj(lam).root()
    normhalf = I(fnorm(lam)).root()
    # Check the sum of the two valuations after multiplication by V.
    cross = sub(k(A, C), k(a, k(B, D)))
    content = I(fnorm(X)) + I(b) * I(fnorm(Y))
    if any(cross):
        content = content + M2 * I(cross)
    J = I(fnorm(V)) * content
    (J * normhalf if odd else J).root()
    # Check their minimum. Multiplication by lambda rather than its
    # inverse leaves the divisibility by 4 of these exponents unchanged.
    T = fmul(V, V)
    if odd:
        T = fmul(T, lam)
    (proj(fmul(T, mu)) + I(b) * proj(fmul(T, nu))).root().root()


def run(root, archive, values):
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
    S = json.loads((root / "sixteen3457/data/midnorm.json").read_text())["P"][1:181]
    assert len(S) == len(set(S)) == 180 and set(map(int, sel["support"])) <= set(S)
    K = Field(src["d"], S)
    assert K.strip(2 * K.k) == 1
    rad = [(mpq(1), mpq(0))]
    for j in range(4):
        n = prod(int(b["coords"][j]) for r, b in enumerate(sel["basis"]) if m >> r & 1)
        t = -1 if n < 0 else 1
        assert n
        for p in map(int, sel["support"]):
            while n % p == 0:
                n //= p
                t = t // p if t % p == 0 else t * p
        assert is_square(abs(n))
        a = scale(pair(src["alpha"][j]), t)
        K.ideal(a).root()
        rad += [K.mul(v, a) for v in rad]
    ds = [W[i] - W[j] for j in range(5) if i != j]
    assert all(K.strip(q) == 1 for q in ds)
    coeffs = json.loads(values.read_text())
    assert len(coeffs) == len(data["factors"])
    for r, z in zip(data["factors"], coeffs):
        verify_factor(K, rad, ds, r, z)
    print(m, i, len(coeffs), "vertical parities verified outside", len(S), "primes")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
