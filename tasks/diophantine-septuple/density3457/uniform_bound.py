"""Finite counts for the four-division and twelve-division prime filters.

The three moving ratios are X(nP+jS)/825 for j=0,1,2. A linear combination
of two independent extra square-class relations can avoid j=0. Test all
relations already avoiding it. Use Python 3.10+ without -O. No input files.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt, prod

if not __debug__:
    raise SystemExit("Assertions required")

PRIMES = (17, 19, 103, 199, 211, 409, 607, 1381)
BASIS = (-1, 5, 77, 2, -3, -11)


def elliptic_data(p):
    assert p > 11 and all(p % q for q in range(2, isqrt(p) + 1))

    def point(x, y):
        assert (y*y - (x+2673)*(x-972)*(x-1100)) % p == 0
        return x % p, y % p

    def add(Q, R):
        if Q is None:
            return R
        if R is None:
            return Q
        x, y = Q
        z, t = R
        if x == z:
            if (y + t) % p == 0:
                return None
            slope = (3*x*x + 1202*x - 4469256)*pow(2*y, -1, p) % p
        else:
            slope = (t-y)*pow(z-x, -1, p) % p
        u = (slope*slope - 601 - x - z) % p
        return point(u, slope*(x-u) - y)

    P, S = point(0, 53460), point(1296, 15876)
    s2 = add(S, S)
    assert s2 is not None and add(s2, S) is None
    multiples = [None]
    for _ in range(12):
        multiples.append(add(multiples[-1], P))
    assert multiples[-1] is None
    order = multiples.index(None, 1)

    def test_value(Q):
        # At a pole X is a local square, since (-X/Y)^2 X reduces to 1.
        # At a zero modulo p use 0, accepting every possible unit class.
        # Multiplying by 825 instead of dividing preserves the square class.
        return 825 * (1 if Q is None else Q[0]) % p

    values = {n: (test_value(add(multiples[n], S)),
                  test_value(add(multiples[n], s2))) for n in (1, 5, 9)}
    return order, values


def sieve():
    # The first four bits represent the extra classes; bits 4 and 5
    # allow multiplication by the known classes -3 and -11.
    D = [prod(q for i, q in enumerate(BASIS) if mask >> i & 1)
         for mask in range(64) if mask & 15]
    assert len(set(D)) == 60
    states = list(product((1, 5, 9), ((1,), (2,), (1, 2)), D))
    assert len(states) == 540
    orders, counts = [], []
    for p in PRIMES:
        order, values = elliptic_data(p)
        squares = {i*i % p for i in range(p)}
        states = [(n, I, d) for n, I, d in states
                  if d * prod(values[n][j-1] for j in I) % p in squares]
        orders.append(order)
        counts.append(len(states))
        print("p, order, survivors", p, order, len(states))
    assert orders == [4, 12, 4, 3, 12, 12, 12, 6]
    assert counts == [270, 195, 100, 50, 26, 13, 7, 1]
    assert states == [(1, (1,), -2)]
    print("Final candidates (n mod 12, subset, D)", states)


def matrix(x):
    a, b, c, d = (x >> i & 1 for i in range(4))
    return b ^ c, b, a ^ b, a ^ b ^ d


def weight(x):
    u, v, w, t = matrix(x)
    return 1 if not (u or v or w or t) else 4 if (u*t ^ v*w) else 2


def proportion(W):
    return Fraction(sum(weight(x) for x in W), 4*len(W))


def spaces():
    assert len({matrix(x) for x in range(16)}) == 16
    subs = {frozenset({0})}
    for v in range(1, 16):
        subs |= {U | {u ^ v for u in U} for U in subs}
    assert len(subs) == 67
    maxima = {}
    for r in range(5):
        row = Counter(proportion(U) for U in subs if len(U) == 2**r)
        maxima[r] = max(row)
        print("dimension, distribution", r, dict(sorted(row.items())))
    assert list(maxima.values()) == [Fraction(1, 4), Fraction(5, 8),
                                     Fraction(13, 16), Fraction(23, 32),
                                     Fraction(43, 64)]
    # If dim W <= 2 then the annihilator has dimension >= 2. Choose
    # two independent masks and multiply their relations if necessary
    # to cancel j=0. The sieve forces the class -2 into K, hence a=d.
    H = frozenset(x for x in range(16) if (x & 1) == (x >> 3))
    planes = Counter(proportion(U) for U in subs if len(U) == 4 and U <= H)
    print("Planes in a=d", dict(sorted(planes.items())))
    assert planes == {Fraction(7, 16): 2, Fraction(9, 16): 4, Fraction(11, 16): 1}
    feasible = [U for U in subs if len(U) >= 8 or U <= H]
    upper = max(map(proportion, feasible)) / 96
    assert upper == Fraction(23, 3072)
    print("With 3 a cube and P divisible by four, upper bound", upper)
    full=max(map(proportion,feasible))*Fraction(7,27*32)
    fixed=maxima[4]*Fraction(7,27*32)
    assert (full,fixed)==(Fraction(161,27648),Fraction(301,55296))
    print("With P divisible by twelve, family upper bound",full,"S3457 exact",fixed)


if __name__ == "__main__":
    sieve()
    spaces()
