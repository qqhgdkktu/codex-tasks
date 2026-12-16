"""Reconstruct the second system of trial elements by congruences, including the former auxiliary primes."""

from functools import lru_cache
from math import prod
from zipfile import ZipFile
from hashlib import sha256
from argparse import ArgumentParser
import json
from gmpy2 import mpz, gcd, remove, is_prime, legendre
from batch import HERE
from classes import S, E, bit
from norm import norm, tower_norm, field, constant, vec
from predict import beta

P = [p for p in range(3, 5000) if is_prime(p) and p not in S]
Q = prod(map(mpz, P))
bases = [(9, 0, 0), (13, 1, 0)]
after = [p for p in range(5001, 8000) if is_prime(p) and p not in S]
testmod = prod(map(mpz, after)) ** 2
assert set(E) <= set(P)


@lru_cache(None)
def adjusted(f):
    T, G = field(*f, [(1, 0), (2, 0)] if f == (0, 0, 16) else [])
    V = [mpz(1)] * 4
    if f in bases:
        for i, col in enumerate(G):
            u = gcd(*col)
            v = prod(mpz(p) ** (remove(u, p)[1] // 2) for p in P if u % p == 0)
            G[i] = [x // (v * v) for x in col]
            assert all(y * v * v == x for y, x in zip(G[i], col))
            V[i] = v
    return T, G, V


@lru_cache(None)
def pick():
    targets = {p for p in P if any(bit(b, p) for b in beta())}
    picked = {}
    for f in bases:
        T, G, V = adjusted(f)
        for h in range(1, 21):
            z = norm(T, G, constant(h), [1] * 4, Q)
            for p in sorted(targets):
                if legendre(z, p) == -1:
                    picked[p] = f, h
                    targets.remove(p)
    assert not targets
    return picked


def crt(values):
    z, M = mpz(0), mpz(1)
    for p, a in values.items():
        z += M * ((a - z) * pow(M, -1, p) % p)
        M *= p
    assert M == Q
    return z


def elements():
    with ZipFile(HERE / "trials.zip") as archive:
        z = json.loads(archive.read("inputs.json"))
        r = json.loads(archive.read("real-input.json"))
    B = beta()
    for name, obj in sorted(z.items()):
        l, m, k, i = map(int, name.split("-"))
        f = l, m, k
        T, G, V = adjusted(f)
        h, cs = 1, 0
        if f in bases:
            use = {p: a for p, (F, a) in pick().items() if f == F and bit(B[i], p)}
            h = crt({p: use.get(p, 1) for p in P})
            cs = crt({p: int(p in use) for p in P})
        M = mpz(obj["scale"]) * 2**15 * prod(S) ** 6
        inv = pow(M, -1, Q)

        def lift(x, t):
            z = (t - x) * inv % Q
            return x + M * (z - Q if z * 2 > Q else z)

        coeffs = [
            [lift(x * v, t if j == 0 else 0) for j, x in enumerate(vec(row))]
            for row, v, t in zip(obj["x"], [1] + V, [h] + [cs] * 4)
        ]
        yield (
            name,
            f,
            coeffs[0],
            coeffs[1:],
            {int(p): v for p, v in obj["want"].items()},
        )
    b = mpz(r["linear"], 16)
    a = mpz(r["constant"], 16)
    assert (a - 1) % b == 0
    M = 4 * prod(S) * Q
    yield "neg", tuple(r["field"]), constant(1 + M * ((a - 1) // b)), [M] * 4, {}


def compute(record):
    name, f, H, C, want = record
    T, G, V = adjusted(f)
    N = norm(T, G, H, C)
    assert N
    for p in S:
        assert bit(N, p) == want.get(p, 0), (name, p)
    assert all(N % p for p in P)
    mod = Q * testmod * 1000000007
    assert N % mod == tower_norm(T, G, H, C, mod)
    raw = bytes([int(N < 0)]) + abs(N).to_bytes((N.bit_length() + 7) // 8, "big")
    return (
        name,
        N.bit_length(),
        int(N < 0),
        sha256(raw).hexdigest(),
        int(N % Q),
        int(N % testmod),
    )


def run(workers):
    from concurrent.futures import ProcessPoolExecutor

    print("Original support", len(S), "extra primes", len(P), "total", len(S) + len(P))
    print(
        "Active good primes", *[sum(x[0] == f for x in pick().values()) for f in bases]
    )
    records = list(elements())
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            result = list(pool.map(compute, records))
    else:
        result = list(map(compute, records))
    vals = {k: (s, z, t) for k, nb, s, hh, z, t in result}
    assert vals["neg"][0] == 1
    for k, nb, s, hh, z, t in result:
        print(k, nb, s, hh)
    errs = []
    for i, b in enumerate(beta()):
        keys = [k for k in vals if k.endswith("-" + str(i))]
        if sum(vals[k][0] for k in keys) % 2 == 0:
            keys.append("neg")
        assert b < 0 and sum(vals[k][0] for k in keys) % 2 == 1
        for p in S:
            c = bit(b, p)
            for k, _, _, _, want in records:
                if k in keys:
                    c ^= want.get(p, 0)
            assert not c
        r = mpz(b)
        for k in keys:
            r = r * vals[k][1] % Q
        assert all(legendre(r, p) == 1 for p in P)
        t = mpz(b)
        for k in keys:
            t = t * vals[k][2] % testmod
        errs.append(t)
        print(
            "target",
            i,
            "factors",
            len(keys),
            "negative correction",
            int("neg" in keys),
            "first nonsquare unit beyond 5000",
            next(p for p in after if legendre(t, p) == -1),
        )
    p = next(p for p in after if all(legendre(v, p) == -1 for v in errs))
    print("Shared obstruction", p, [int(t % p) for t in errs])
    cop = [p for p in after if all(x[2] % p for x in vals.values())]
    from glue import pivots

    def column(x):
        return sum(int(legendre(x, p) < 0) << j for j, p in enumerate(cop))

    columns = [column(x[2]) for x in vals.values()]
    r1 = pivots(columns)
    r2 = pivots(columns + list(map(column, beta())))
    assert r2 == r1 + 4
    print("Unit primes tested above 5000", len(cop), "column ranks", r1, r2)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    run(parser.parse_args().workers)
