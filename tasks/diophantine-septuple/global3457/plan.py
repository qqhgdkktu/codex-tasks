"""Local characters; branch numbers follow weights.py."""

import os, sys, json
from pathlib import Path
from collections import Counter

T = Path(os.environ["T"])
sys.path.insert(0, str(T / "tower3457"))
from weights import *
from direct import ph
from functools import lru_cache
from gmpy2 import mpz, legendre

S = set(midnorm["P"][1:181]) | {0}
P = [0] + midnorm["P"][1:]
groups = {g["m"]: g for g in midnorm["charts"]}


def additional():
    import math

    M = math.prod(midnorm["P"][1:])
    primes = set()
    for C in groups.values():
        for g in C["items"]:
            for x, y, t, z in g["terms"]:
                a = math.gcd(int(x), int(y), int(z)) * abs(int(t))
                while math.gcd(a, M) > 1:
                    a //= math.gcd(a, M)
                if a != 1:
                    assert ZZ(a).is_prime(proof=True)
                    primes.add(a)
    return sorted(primes)


extra_primes = additional()
assert len(extra_primes) == 58 and not set(P) & set(extra_primes)
P += extra_primes
assert len(set(P)) == len(P) == 789


def xor(z):
    return [z[0] ^ z[1] ^ z[2] ^ z[3] ^ a for a in z]


@lru_cache(None)
def fld(l, p, prec=0):
    k = [d, e][l]
    if p:
        F = Qp(p, prec or (420 if p <= 7 else 122 if p < 1000 else 63))
        K, g = dual(p, F, k)
    else:
        K = F = RealIntervalField(prec or 35000)
        g = F(k).sqrt()
    return K, [g, -g] if K == F else [g]


def baseval(p, z):
    if not p:
        assert not z.contains_zero()
        return int(z < 0)
    assert z and z.precision_relative() > 9
    if p != 2:
        return 2 * int(z.valuation() % 2) + int(not z.unit_part().is_square())
    raise ValueError


@lru_cache(None)
def chart(m):
    group = groups[m]
    mid = [(ZZ(q["x"]), ZZ(q["y"])) for q in group["items"]]
    return group["l"], mid, row(m)[:4]


def get(m, p, b=0, prec=0):
    l, H, D = chart(m)
    K, L = fld(l, p, prec)
    r = L[b]
    A = [a * x for a, x in zip(alpha_at(l, r), D)]
    return K, r, A, [x + y * r for x, y in H]


def gen():
    output = []
    ct = Counter()
    for m in groups:
        l, H, D = chart(m)
        print("mask", m, flush=True)
        for p in P:
            if p not in S and all((x * x - [d, e][l] * y * y) % p for x, y in H):
                continue
            for b in range(len(fld(l, p)[1])):
                K, r, A, Z = get(m, p, b)
                if p == 2:
                    R, I, ids, ss = basis(A)
                    h2 = cmps(
                        l,
                        [
                            Z[(j + 1) % 4] * Z[(j + 2) % 4] * Z[(j + 3) % 4]
                            for j in range(4)
                        ],
                        A,
                        K,
                        r,
                    )
                    print("dyadic", m, I, h2, flush=True)
                    output.append([p, m, b, I, h2])
                    continue
                h = xor([baseval(p, z) for z in Z])
                if not any(h):
                    continue
                if p not in S and all(not z & 2 for z in h):
                    continue
                if p:
                    R, I, ids, ss = basis(A)
                    assert len(R) <= 2
                    v = baseval(p, R[1]) if I else 0
                    q = int(K.residue_field().order() % 4 == 3)
                    if I:
                        assert all(
                            not (
                                (z & 1) * (v >> 1) ^ (z >> 1) * ((v & 1) ^ q * (v >> 1))
                            )
                            for z in h
                        )
                    if p not in S:
                        assert not I
                else:
                    I = []
                    v = 0
                    assert all(a > 0 for a in A)
                ct[
                    "outside"
                    if p not in S
                    else "real"
                    if p == 0
                    else "ram"
                    if v >= 2
                    else "unr"
                    if v
                    else "split"
                ] += 1
                output.append([p, m, b, I, h])
    assert len(output) == 2258 and len(set(tuple(r[:3]) for r in output)) == 2258
    print(ct)
    Path("needs.json").write_text(json.dumps(output) + "\n")


def cmps(l, Z, A, K, r):
    # Return canonical representatives modulo the Kummer kernel.
    candidates = [
        K(-1),
        K(2),
        K(5),
        r,
        K(1) + r,
        K(1) + K.uniformizer(),
        K(1) + K.uniformizer() ** 3,
        K(1) + K.uniformizer() ** 5,
    ]
    vals = [K(1)]
    for u in candidates:
        if not any((u / v).is_square() for v in vals):
            vals += [t * u for t in vals]
    assert len(vals) == 16
    return [[int(ph(z, v, l) < 0) for z in Z] for v in vals]


if __name__ == "__main__":
    gen()
