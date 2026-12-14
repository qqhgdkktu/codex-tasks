"""Finite-field order and an independent tangent test on odd quintics.

Use plain Python 3.9 or later. No special packages or precomputed slope data.
    python3 directions.py S3457.csv
    python3 directions.py screen.csv --id S3457 --prime 37
    python3 directions.py targets.csv
    python3 directions.py jets.json --require-transverse

Input is a CSV with id, entries (or canonical_values), and p (or primes).
Each specified prime must give good reduction and force x = 0 modulo p.
With no prime column the default is 37. The single S3457 row needs no header.
The calculation only addresses the local implication, not a global rank bound.
"""

import argparse
import csv
import json
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt


class ExceptionalChart(Exception):
    """Retry with another translating divisor when a denominator is not a unit."""


def plus(a, b, scale=1):
    out = list(a) + [0] * max(0, len(b) - len(a))
    for j, t in enumerate(b):
        out[j] += scale * t
    return out


def times(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def divide(h, U, m):
    """Quotient and remainder by a monic polynomial. Low coefficients first."""
    assert U[-1] == 1
    n = len(U) - 1
    h = list(h) + [0] * max(0, n - len(h))
    q = [0] * (len(h) - n)
    for i in reversed(range(len(q))):
        q[i] = h[n + i] % m
        for j in range(n):
            h[i + j] -= U[j] * q[i]
    return q, [z % m for z in h[:n]]


def rem(h, U, m):
    return divide(h, U, m)[1]


def unit(x, m):
    if gcd(x, m) != 1:
        raise ExceptionalChart
    return pow(x, -1, m)


def ratio(num, den, U, m):
    """Divide by a unit of (Z/m)[u]/U, with U a monic quadratic."""
    b, a, _ = U
    r, s = rem(den, U, m)
    c = unit(r * r - a * r * s + b * s * s, m)
    inv = [(r - a * s) * c, -s * c]
    assert rem(times(inv, den), U, m) == [1, 0]
    return rem(times(num, inv), U, m)


class Model:
    def __init__(self, f, p, m):
        self.p = p
        self.m = m
        self.f = [t % m for t in f]
        self.lead_inverse = unit(f[5], m)

    def verify(self, U, V):
        assert len(U) <= 3 and U[-1] == 1 and len(V) == 2
        assert not any(V[len(U) - 1 :])
        assert not any(rem(plus(self.f, times(V, V), -1), U, self.m))
        return U, V

    def reflect(self, D):
        U, V = D
        return U, [(-t) % self.m for t in V]

    def reduce(self, G, W):
        # The two residual intersection points of v=W with v^2=f.
        q, r = divide(plus(self.f, times(W, W), -1), G, self.m)
        assert not any(r) and len(q) == 3
        c = unit(q[-1], self.m)
        U = [c * t % self.m for t in q]
        V = rem([-x for x in W], U, self.m)
        return self.verify(U, V)

    def increment(self, D):
        # Add [(0,1)-infinity]. A common point at (0,-1) cancels
        # on the special fibre. A double point at (0,1) uses interpolation.
        U, V = D
        m, p = self.m, self.p
        if U[0] % p:
            c = (1 - V[0]) * unit(U[0], m) % m
        elif (1 + V[0]) % p:
            q, r = divide(plus(self.f, times(V, V), -1), U, m)
            assert not any(r)
            c = q[0] * unit(1 + V[0], m) % m
        else:
            if m != p:
                raise ExceptionalChart
            assert not U[0] and V[0] == p - 1
            L = U[1:]
            return self.verify(L, (rem(V, L, m) + [0, 0])[:2])
        W = [t % m for t in plus(V, U, c)]
        assert W[0] == 1
        G = [0] + U
        if len(G) <= 3:
            return self.verify(G, W)
        return self.reduce(G, W)

    def order(self):
        assert self.m == self.p
        D = ([1], [0, 0])
        for n in range(1, (2 * self.p + 2) ** 2 + 1):
            D = self.increment(D)
            if D[0] == [1]:
                return n
        raise ArithmeticError("No return to the identity within search range")

    def twice(self, D):
        U, V = D
        q, r = divide(plus(self.f, times(V, V), -1), U, self.m)
        assert not any(r)
        H = ratio(q, [2 * x for x in V], U, self.m)
        return self.reduce(times(U, U), plus(V, times(H, U)))

    def combine(self, D, E):
        U, V = D
        L, T = E
        H = ratio(plus(T, V, -1), U, L, self.m)
        return self.reduce(times(U, L), plus(V, times(H, U)))

    def shifted(self, D, n):
        # Invariant X = D + k*D0, with k the processed binary prefix.
        other = self.reflect(D)
        shifts = [other, self.increment(other)]
        X = self.increment(D)
        for digit in bin(n)[3:]:
            X = self.combine(self.twice(X), shifts[int(digit)])
        return X

    def translations(self):
        p, m = self.p, self.m
        for a in range(p):
            for b in range(1, p):
                # Include nonsplit separable quadratics.
                if (a * a - 4 * b) % p == 0:
                    continue
                U = [b, a, 1]
                e, h = rem(self.f, U, p)
                for s in range(p):
                    if s:
                        ts = [(h + a * s * s) * pow(2 * s, -1, p) % p]
                    elif h:
                        continue
                    else:
                        ts = [t for t in range(1, p) if (t * t - e) % p == 0]
                    for t in ts:
                        if (t * t - b * s * s - e) % p:
                            continue
                        V = [t, s]
                        try:
                            delta = ratio(
                                plus(self.f, times(V, V), -1), [2 * t, 2 * s], U, m
                            )
                        except ExceptionalChart:
                            continue
                        lift = [x % m for x in plus(V, delta)]
                        yield self.verify(U, lift)

    def direction(self, D, E):
        U, V = D
        L, T = E
        p = self.p
        assert all((u - v) % p == 0 for u, v in zip(U + V, L + T))
        assert (U[1] ** 2 - 4 * U[0]) % p
        h = [(a - b) // p for a, b in zip(L, U)]
        z = ratio(h, V, U, p)
        # Sum the root displacements against du/v and u du/v.
        return (-z[1] % p, -rem([0] + z, U, p)[1] % p)


def local_model(T, p):
    assert len(set(T)) == len(T) == 6 and 0 not in T
    assert p > 2 and all(p % k for k in range(2, isqrt(p) + 1))
    for a, b in combinations(T, 2):
        v = 1 + a * b
        assert (
            v >= 0
            and isqrt(v.numerator * v.denominator) ** 2 == v.numerator * v.denominator
        )
    m = p * p
    a = [t.numerator * pow(t.denominator, -1, m) % m for t in T]
    sq = {t * t % p for t in range(p)}
    assert len({t % p for t in a}) == 6
    assert {t % p in sq for t in a if t % p} == {True, False}
    assert [r for r in range(p) if all((1 + t * r) % p in sq for t in a)] == [0]
    f = [1]
    for t in a[:-1]:
        f = times(f, [1, t - a[-1]])
    return [t % m for t in f]


def certificate(T, p):
    f = local_model(T, p)
    n = Model(f, p, p).order()
    M = Model(f, p, p * p)
    for D in M.translations():
        try:
            E = M.shifted(D, n)
            direction = M.direction(D, E)
        except ExceptionalChart:
            continue
        return n, direction, D, E
    raise ExceptionalChart("No suitable auxiliary divisor for this chain")


def load(path):
    with open(path, newline="", encoding="utf-8") as src:
        if str(path).lower().endswith(".json"):
            for row in json.load(src):
                yield dict(row, entries=" ".join(row["T"]), p=str(row["p"]))
            return
        reader = csv.reader(src)
        row = next(reader)
        if row[0] == "S3457":
            yield {"id": row[0], "entries": row[1]}
            return
        for values in reader:
            if values:
                yield dict(zip(row, values))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("csv")
    ap.add_argument("--id")
    ap.add_argument("--prime", type=int)
    ap.add_argument("--require-transverse", action="store_true")
    args = ap.parse_args()
    count = 0
    print("id,p,n,lambda0,lambda1,U0,V0,U1,V1")
    for row in load(args.csv):
        code = row["id"]
        if args.id and code != args.id:
            continue
        primes = (
            [args.prime]
            if args.prime
            else list(map(int, (row.get("p") or row.get("primes") or "37").split()))
        )
        T = tuple(map(Q, (row.get("entries") or row["canonical_values"]).split()))
        for p in primes:
            n, (x, y), D, E = certificate(T, p)
            if args.require_transverse:
                assert y != 0, (code, p, "tangent or zero")
            if not args.prime or str(args.prime) == row.get("p"):
                if row.get("n"):
                    assert n == int(row["n"])
                if "c" in row and "e" in row:
                    assert (
                        int(row["c"]) % p and int(row["c"]) * y % p == int(row["e"]) % p
                    )
            print(
                code,
                p,
                n,
                x,
                y,
                *(" ".join(map(str, v)) for v in D + E),
                sep=",",
                flush=True,
            )
            count += 1
    assert count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main()
