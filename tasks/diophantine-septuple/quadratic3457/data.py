"""Shared input and exact model. No dependency other than Python 3.10+."""

import json
import math
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from pathlib import Path

from parameters import INDEX

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
BASE = Path(__file__).resolve().parent
assert INDEX in (3, 5, 7, 9, 11)
AUX = 101 if INDEX == 7 else 83
HERE = BASE if INDEX == 5 else BASE / f"v{INDEX}"

packet = json.loads((HERE / "packet.json").read_text())
T = tuple(map(Q, packet["T"]))
W = tuple(packet["roots"])
support = sorted(int(p) for p in packet["selmer"] if p != "0")


def sqrtq(q):
    r = Q(math.isqrt(q.numerator), math.isqrt(q.denominator))
    assert r * r == q
    return r


def valuation(n, p):
    if not n:
        raise ValueError("valuation of zero")
    n = abs(n)
    result = 0
    while n % p == 0:
        result += 1
        n //= p
    return result


def val(q, p):
    return valuation(q.numerator, p) - valuation(q.denominator, p)


def red(x, m):
    return int(x.numerator * pow(x.denominator, -1, m) % m)


@lru_cache(None)
def lucas():
    return json.loads((BASE / "lucas.json").read_text())


@lru_cache(None)
def prime(p):
    if p < 10**7 or INDEX == 5:
        return p >= 2 and all(p % d for d in range(2, math.isqrt(p) + 1))
    # Lucas' criterion. The order of a modulo p equals p-1.
    a, powers = lucas()[str(p)]
    factors = {int(q): e for q, e in powers.items()}
    assert len(factors) == len(powers) and all(
        2 <= q < p and e >= 1 and prime(q) for q, e in factors.items()
    )
    assert math.prod(q**e for q, e in factors.items()) == p - 1
    return pow(a, p - 1, p) == 1 and all(pow(a, (p - 1) // q, p) != 1 for q in factors)


V = Q(W[1] - W[0]) / (-1 / T[1] + 1 / T[0])
U = W[0] + V / T[0]
L = sqrtq(V**5 / math.prod(T[:5]))
assert all(U - V / t == w for w, t in zip(W, T))
assert all(d.denominator == 1 for d in (U, V, L)) and len(set(W)) == 5 and len(W) == 5
U, V, L = int(U), int(V), int(L)
P0 = (U, L)
P1 = (U + V * T[5], L * sqrtq(math.prod(1 + t * T[5] for t in T[:5])))
disc = 2**8 * math.prod((a - b) ** 2 for a, b in combinations(W, 2))
dE = 2**4 * math.prod((a - b) ** 2 for a, b in combinations([-2673, 972, 1100], 2))
assert len(T) == len(set(T)) == 6 and all(T)
assert T[1:3] + T[4:5] == (Q(-55, 36), Q(-27, 20), Q(5, 9))
assert all(sqrtq(1 + a * b) > 0 for a, b in combinations(T, 2))
for t in T:
    q = 1 + t * t
    assert Q(math.isqrt(q.numerator), math.isqrt(q.denominator)) ** 2 != q
assert len(set(support)) == len(support) == {3: 27, 5: 56, 7: 86, 9: 106, 11: 122}[
    INDEX
] and all(prime(p) and disc % p == 0 for p in support)
assert math.prod(p ** valuation(disc, p) for p in support) == disc
assert math.prod(p ** valuation(dE, p) for p in support) == dE
for n in (abs(V), 1485):
    assert math.prod(p ** valuation(n, p) for p in support) == n
assert all(d % AUX for d in (disc, dE, V, L))


def is_square(q):
    return (
        q >= 0
        and math.isqrt(q.numerator) ** 2 == q.numerator
        and math.isqrt(q.denominator) ** 2 == q.denominator
    )


for t in T:
    assert any(not is_square(1 - u / t) for u in T if u != t)
