"""Local products at explicitly listed odd primes of good reduction.

Use the unscaled second projector (common denominator factor 1).
Only even valuations of beta and gamma are accepted. Arithmetic uses
integers modulo p^n in a fixed unramified quadratic extension.
"""

from functools import lru_cache
from gmpy2 import mpq
from zipfile import ZipFile
from pathlib import Path
from math import prod, isqrt
from hashlib import sha256
import json, sys

if not __debug__:
    raise RuntimeError("Enable assertions")
here = Path(__file__).resolve().parent
root = here.parents[1]


def read(path):
    return json.loads((root / path).read_text())


crt = read("unbounded/genus2/certificates/fast_cert.json")
src = read("rank3457/quadratic/twistpt.json")
sel = crt["selmer"]
W = list(map(int, crt["curve"]["quintic_roots"]))
charts = [47, 50, 38, 34, 37, 43, 42]
old = set(map(int, sel["support"])) | {317, 353, 433, 887}
hashes = read("sixteen3457/data/model-hashes.json")
expanded = read("tower3457/data/expanded-sha256.json")


def delta(m, j):
    n = prod(int(b["coords"][j]) for r, b in enumerate(sel["basis"]) if m >> r & 1)
    assert n
    t = -1 if n < 0 else 1
    for p in map(int, sel["support"]):
        while n % p == 0:
            n //= p
            t = t // p if t % p == 0 else t * p
    assert isqrt(abs(n)) ** 2 == abs(n)
    return t


def pair(row):
    return tuple(map(mpq, row))


@lru_cache(None)
def model(m):
    l = int(m not in charts[:3])
    k = int(src[l]["d"])
    al = [tuple(z * delta(m, j) for z in pair(src[l]["alpha"][j])) for j in range(4)]

    def co(c):
        return list(map(pair, c))

    with ZipFile(root / "sixteen3457/data/models.zip") as ar:
        buf = ar.read(f"{m}.json")
        assert sha256(buf).hexdigest() == hashes[str(m)]
        gamma = list(map(co, json.loads(buf)))
    H = []
    with ZipFile(root / "tower3457/data/expanded.zip") as ar:
        for i in range(4):
            key = f"{m}-{i}.json"
            buf = ar.read(key)
            assert sha256(buf).hexdigest() == expanded[key]
            H.append(co(json.loads(buf)["lift"]))
    return k, al, gamma, H


@lru_cache(None)
def factors(m, i):
    with ZipFile(here / f"{m}-{i}.zip") as ar:
        rec = json.loads(ar.read("projector.json"))
    assert (rec["m"], rec["i"]) == (m, i)
    return [(M, N, P, tuple(map(pair, row))) for M, N, P, *row in rec["factors"]]


class Residues:
    def __init__(self, p, n):
        assert (
            2 < p < 100000
            and all(p % q for q in range(2, isqrt(p) + 1))
            and p not in old
        )
        assert len({w % p for w in W}) == 5
        self.p = p
        self.n = n
        self.mod = p**n
        self.u = next(i for i in range(2, p) if pow(i, (p - 1) // 2, p) == p - 1)
        self.squares = {x * x % p: x for x in range(1, (p + 1) // 2)}

    def mul(self, x, y):
        a, b = x
        c, d = y
        return (a * c + self.u * b * d) % self.mod, (a * d + b * c) % self.mod

    def val(self, x):
        a, b = x
        v = 0
        while not (a % self.p or b % self.p):
            v += 1
            if v >= self.n:
                raise ArithmeticError("valuation beyond modulus")
            a //= self.p
            b //= self.p
        return v

    def root(self, t):
        p = self.p
        assert t % p
        ext = t % p not in self.squares
        if ext:
            t = t * pow(self.u, -1, self.mod) % self.mod
        s = self.squares[t % p]
        h = 1
        while h < self.n:
            h = min(2 * h, self.n)
            a = p**h
            s = (s + (t - s * s) * pow(2 * s, -1, a)) % a
        assert (s * s - t) % self.mod == 0
        return (0, s) if ext else (s, 0)

    def monomials(self, rad):
        tab = [(1, 0)]
        for x in rad:
            tab.extend([self.mul(y, x) for y in tab])
        return tab

    def embed(self, r, rows):
        # Clear one common p-power before reduction. All coefficients
        # and both components of the base embedding share this scale.
        p = self.p
        powers = []
        for pair0 in rows:
            for z in pair0:
                a = int(z.denominator)
                h = 1
                while a % p == 0:
                    h *= p
                    a //= p
                powers.append(h)
        C = max(powers)

        def reduce(z):
            t = z * C
            return (
                int(t.numerator % self.mod)
                * pow(int(t.denominator % self.mod), -1, self.mod)
                % self.mod
            )

        coeff = [(reduce(x) + r * reduce(y)) % self.mod for x, y in rows]
        return self.val((C, 0)), coeff

    def evaluate(self, co, b):
        v, x = co
        assert len(x) == len(b)
        return v, (
            sum(t * a for t, (a, _) in zip(x, b)) % self.mod,
            sum(t * a for t, (_, a) in zip(x, b)) % self.mod,
        )

    def status(self, co, b, inert):
        c, z = self.evaluate(co, b)
        v = self.val(z)
        a, d = [t // (self.p**v) % self.p for t in z]
        if not inert:
            assert not d
        unit = a * a - self.u * d * d if inert else a
        sign = pow(unit, (self.p - 1) // 2, self.p)
        assert sign in [1, self.p - 1]
        return v - c, int(sign != 1)

    def base(self, m):
        k, aa, gamma, H = model(m)
        s, y = self.root(k)
        assert not y
        components = []
        for r in (s, -s):
            c, al = self.embed(r, aa)
            assert not c
            rad = list(map(self.root, al))
            mask0 = next((1 << j for j, t in enumerate(rad) if t[1]), 0)
            G = [self.embed(r, a) for a in gamma]
            B = [self.embed(r, a) for a in H]
            for mask in range(16):
                if mask & mask0:
                    continue
                br = self.monomials(
                    [
                        ((-a) % self.mod, (-b) % self.mod) if mask >> j & 1 else (a, b)
                        for j, (a, b) in enumerate(rad)
                    ]
                )
                gm = [self.status(q, br, bool(mask0))[0] for q in G]
                assert all(not v % 2 for v in gm), (m, self.p, "ramified gamma", gm)
                h = [self.status(q, br, bool(mask0)) for q in B]
                components.append((r, mask, br, h, bool(mask0)))
        assert sum(2 if z[-1] else 1 for z in components) == 32
        return components

    def project(self, m, i, components):
        D = self.monomials([self.root(W[i] - w) for j, w in enumerate(W) if j != i])
        data = factors(m, i)
        out = []
        for r in dict.fromkeys(c[0] for c in components):
            fac = [(M, N, P, *self.embed(r, co)) for M, N, P, co in data]
            for t, mask, br, h, inert in components:
                if t != r:
                    continue
                v = sum(z[0] for j, z in enumerate(h) if i != j)
                assert v % 2 == 0, (m, i, self.p, "odd valuation", v)
                ns = sum(z[1] for j, z in enumerate(h) if i != j) % 2
                a = b = 0
                for M, N, P, c, (A, B, C, F) in fac:
                    x, y = br[M]
                    X = (A + B * x, B * y)
                    Y = self.mul((C + F * x, F * y), self.mul(br[P], D[N]))
                    u = (
                        self.val(((X[0] + Y[0]) % self.mod, (X[1] + Y[1]) % self.mod))
                        - c
                    )
                    w = (
                        self.val(((X[0] - Y[0]) % self.mod, (X[1] - Y[1]) % self.mod))
                        - c
                    )
                    b += u
                    if N.bit_count() % 2:
                        a += u + w
                assert not a % 2
                sign = (-1) ** ((a // 2 - b) * ns % 2)
                out.append((r % self.p, mask, 1 + int(inert), v, ns, a // 2, b, sign))
        return out


def run(p, n, selected=None):
    R = Residues(p, n)
    out = {}
    for m in charts:
        cols = [i for i in range(4) if not selected or (m, i) in selected]
        if not cols:
            continue
        v = R.base(m)
        for i in cols:
            out[f"{m}-{i}"] = R.project(m, i, v)
    return out


def report(p, data):
    r = [a[-1] for rows in data.values() for a in rows]
    print(
        p,
        len(data),
        "projectors",
        len(r),
        "local terms",
        r.count(-1),
        "negative",
        "product",
        prod(r),
        flush=True,
    )


if __name__ == "__main__":
    for p in map(int, sys.argv[1:]):
        a = run(p, 12)
        assert run(p, 20) == a
        report(p, a)
