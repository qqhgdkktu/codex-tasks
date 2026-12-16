"""Check twenty quadratic norm factors and local norm witnesses over each base."""

import json
from collections import defaultdict
from math import gcd, prod
import fibres
from fibres import HERE, coord, points, rank, support, unit, inds
from sage.all import ZZ, QQ, Qp, RealIntervalField, prime_range
from gmpy2 import legendre

D = {i: u[0] for i, u in points.items()}
A = {
    int(i): [(QQ(x), QQ(y)) for x, y in a]
    for i, a in json.loads((HERE / "middle.json").read_text()).items()
}
raw = json.loads((HERE / "weights.json").read_text())
weights = {i: [raw[f"{j}-{i}"] for j in range(4)] for i in D}
GA = [[prod(coord[j][h] for j in inds(m)) for h in range(4)] for m in range(32)]
cover = defaultdict(set)
witnesses = {}


def full(p):
    return (
        p != 2
        and rank(sum(unit(x, p) << (2 * i) for i, x in enumerate(c)) for c in coord[:5])
        == 4
    )


def symbol(a, p):
    if not p:
        assert not a.contains_zero()
        return int(a < 0)
    assert a and a.precision_relative() > 20
    if p == 2:
        return (
            4 * int(a.valuation() % 2)
            + {1: 0, 3: 3, 5: 2, 7: 1}[int(a.unit_part().residue(3))]
        )
    return 2 * int(a.valuation() % 2) + int(not a.unit_part().is_square())


def suitable(p, i, r, goal):
    # At high rank, one label giving a split middle fibre suffices.
    # Otherwise we keep every possible label of the local test.
    a = [symbol(x + y * r, p) for x, y in A[i]]
    opts = tuple(
        m
        for m in range(32)
        if all(
            (a[j] ^ symbol(r.parent()(z), p)) == goal[j] for j, z in enumerate(GA[m])
        )
    )
    assert opts, (p, i, a, goal)
    return opts


def active(p, i, r, parity=False):
    a = [symbol((x + y * r) * q, p) for c, x, y, z, q in weights[i]]
    if parity:
        return any(t >> 1 for t in a)
    return any(a)


def witness(p, i, s, F, goal, kind):
    # H was formed from P+s*C. The marked point is -s*C.
    r = -s * F(D[i]).sqrt()
    assert not active(p, i, -r), (p, i, s, "opposite")
    opts = suitable(p, i, r, goal)
    if kind == "unramified" and p == 106207:
        assert not active(p, i, r, True)
    obs = (i, s, opts, active(p, i, r))
    if (p, kind) in witnesses:
        assert obs == witnesses[p, kind]
    witnesses[p, kind] = obs
    if obs[-1]:
        cover[i].update((m,) for m in opts)


def at_support():
    special = {p: i for (p, kind), (i, *_) in witnesses.items()}
    assert len(special) == 45 and len(witnesses) == 46
    assert {p for p in support if not full(p)} == set(special)
    assert witnesses[137, "ramified"][:2] == witnesses[137, "unramified"][:2]
    for p in support:
        F = Qp(p, 300)
        for i, d in D.items():
            if special.get(p) == i:
                continue
            if F(d).is_square():
                for h in (1, -1):
                    r = h * F(d).sqrt()
                    if active(p, i, r):
                        assert full(p)
                        cover[i].add(suitable(p, i, r, [0] * 4))
            else:
                for c, x, y, z, q in weights[i]:
                    assert F(c).is_square()
                    v = F(c).sqrt() * z
                    b = 2 * q * (x + v)
                    if not b:
                        b = 2 * q * (x - v)
                    assert b and b.precision_relative() > 20
                    assert b.is_square() or (b * d).is_square()
    R = RealIntervalField(3200)
    for i, d in D.items():
        for h in (1, -1):
            r = h * R(d).sqrt()
            if active(0, i, r):
                cover[i].add(suitable(0, i, r, [0] * 4))


def factors():
    extra = set()
    candidates = [int(p) for p in prime_range(3, 2400) if p not in support]
    for j in range(4):
        target = prod(a for k, a in enumerate(coord[5]) if j != k)
        assert QQ(ZZ(prod(weights[i][j][0] for i in D)) / ZZ(target)).is_square()
        T = abs(target)
        beta = -1 if target < 0 else 1
        for p in support:
            while not T % p:
                T //= p
                beta = beta // p if not beta % p else beta * p
        assert T == 1
        print("Torsion coefficient", j, beta)
    for i, d in D.items():
        t = 1
        for c, x, y, z, q in weights[i]:
            assert (
                q * z
                and x * x - d * y * y == c * z * z
                and gcd(x, y, z) == 1
                and gcd(z, d) == 1
            )
            t *= abs(c * q)
        for p in support:
            while not t % p:
                t //= p
        for p in candidates:
            if t % p:
                continue
            assert full(p) and legendre(d, p) == 1
            extra.add(p)
            while not t % p:
                t //= p
            F = Qp(p, 250)
            for sign in (-1, 1):
                r = sign * F(d).sqrt()
                if active(p, i, r, True):
                    cover[i].add(suitable(p, i, r, [0] * 4))
        assert t == 1
    print("Auxiliary good primes", len(extra), "largest", max(extra))
    assert len(extra) == 165 and max(extra) == 2381


def choose(i):
    from functools import lru_cache

    rows = cover[i]
    required = {0, 16} | {v[0] for v in rows if len(v) == 1}

    @lru_cache(None)
    def search(remaining):
        if not remaining:
            return ()
        edge = min(remaining, key=lambda r: (len(r), r))
        return min(
            ((j,) + search(tuple(t for t in remaining if j not in t)) for j in edge),
            key=len,
        )

    labels = required | set(
        search(tuple(sorted(r for r in rows if required.isdisjoint(r))))
    )
    assert all(not labels.isdisjoint(r) for r in rows)
    print("Sufficient middle labels", i, len(labels), sorted(labels))
    return len(labels)


if __name__ == "__main__":
    fibres.run(witness)
    factors()
    at_support()
    print("Active low-rank tests", sum(z[-1] for z in witnesses.values()))
    print("Sufficient number of upper norm groups", 2 * sum(choose(i) for i in D))
