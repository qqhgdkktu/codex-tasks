"""Reconstruct common quintuples and interpolate every regular extension.

Usage with Python and gmpy2:
    python recheck.py vertices.txt edges.txt census.csv bank.csv [--extra]

Pass --extra to include inverse, triple and Gibbs rules from further.py.
Counts indexed by k=3 or 4 in this file use k selected members of a
five-clique to form a regular (k+1)-tuple. Routes exclude zero and repetitions.
Each successful route produces a candidate compatible with the whole clique.
A single successful incidence (clique, candidate) may have multiple routes.

This verifier reconstructs the rational vertex set, checks all listed edges,
enumerates its cliques and solves polynomial conditions on every signed
five-clique. It does not check all missing pairs in the supplied edge list.
"""

import csv
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations as choose
from math import prod
from pathlib import Path

from gmpy2 import is_square, isqrt
from gmpy2 import mpq as Q

DIGESTS = (
    "c8a6bfcf1f94cd9f515ab197491a88ca0089e928d81d5d42046fd292a4684616",
    "f138ab959d67afb1e9a146e6326441d29f26176424a28a06b79542c76398f88e",
    "d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496",
    "042b247765b5ac8fcd700e229efe419acd5bd25630eec10cb53f4dc3c9451adc",
)


def edge(a, b):
    v = 1 + a * b
    return is_square(v.numerator * v.denominator)


def canonical(v):
    u = tuple(sorted(v))
    return min(u, tuple(-x for x in u[::-1]))


def seeds(census, bank):
    universe = set()
    six = set()
    near = set()
    for path, col, size in [(census, "entries", 6), (bank, "entries_sorted", 7)]:
        with path.open(newline="") as stream:
            for row in csv.DictReader(stream):
                v = tuple(map(Q, row[col].split()))
                assert len(v) == len(set(v)) == size and 0 not in v
                bad = [p for p in choose(v, 2) if not edge(*p)]
                for x in v:
                    universe.update((x, -x, 1 / x, -1 / x))
                if size == 6:
                    assert not bad
                    six.add(canonical(v))
                else:
                    (failed,) = bad
                    near.add(canonical(v))
                    for f in failed:
                        six.add(canonical(x for x in v if x != f))
    # The sole seed class in height/census-5000.txt not already among
    # census and the two sextuple halves of each bank row.
    local = tuple(
        map(
            Q,
            [
                "2107/2760",
                "1495/168",
                "3195/1288",
                "-253/3360",
                "3584/345",
                "-153/1610",
            ],
        )
    )
    assert canonical(local) not in six and all(edge(x, y) for x, y in choose(local, 2))
    six.add(canonical(local))
    for x in local:
        universe.update((x, -x, 1 / x, -1 / x))
    for a in range(1, 201):
        for b in range(1, 201):
            universe.update((Q(a, b), Q(-a, b)))
    return universe, six, near


def graph(vertices, edges, universe):
    with vertices.open() as f:
        xs = [Q(*map(int, row.split())) for row in f]
    assert len(set(xs)) == len(xs) == len(universe) and set(xs) == universe
    assert all(xs[i ^ 1] == -x for i, x in enumerate(xs))
    adj = [set() for _ in xs]
    with edges.open() as f:
        for row in f:
            i, j = map(int, row.split())
            assert 0 <= j < i < len(xs) and j not in adj[i]
            assert edge(xs[i], xs[j])
            adj[i].add(j)
            adj[j].add(i)
    assert all({j ^ 1 for j in adj[i]} == adj[i ^ 1] for i in range(0, len(xs), 2))
    return xs, adj


def five_cliques(adj):
    # Orient by input index. A clique has a unique
    # increasing order. Intersections retain precisely its later neighbours.
    after = [{j for j in v if j > i} for i, v in enumerate(adj)]
    counts = Counter()

    def descend(prefix, pool):
        if prefix:
            counts[len(prefix)] += 1
        if len(prefix) == 5:
            yield tuple(sorted(prefix))
        else:
            for i in pool:
                yield from descend(prefix + (i,), after[i] & pool)

    fives = list(descend((), set(range(len(adj)))))
    assert len(fives) == len(set(fives))
    print("cliques", sorted(counts.items()), flush=True)
    return fives


def value(U, x):
    # R_4 or R_5 from the elementary symmetric functions at trial value x.
    a, b, c = U[:3]
    d = U[3] if len(U) == 4 else Q(0)
    s = a + b + c + d + x
    p = a * b + (a + b) * c + (a + b + c) * d + (a + b + c + d) * x
    t = a * b * c * d + x * (a * b * c + (a * b + a * c + b * c) * d)
    return (s - a * b * c * d * x) ** 2 - 4 * (1 + p + t)


def interpolate(U):
    f0 = value(U, 0)
    left, right = value(U, -1), value(U, 1)
    A = (left + right) / 2 - f0
    B = (right - left) / 2
    assert (not A) == (len(U) == 4 and prod(U) == 1)
    if A:
        disc = B * B - 4 * A * f0
        assert disc >= 0 and is_square(disc.numerator) and is_square(disc.denominator)
        delta = Q(isqrt(disc.numerator), isqrt(disc.denominator))
        roots = {(-B + delta) / (2 * A), (-B - delta) / (2 * A)}
    else:
        # Distinct entries rule out the zero polynomial. No division by A.
        assert B or f0
        roots = {-f0 / B} if B else set()
    a, b, c = U[:3]
    d = U[3] if len(U) == 4 else Q(0)
    for x in roots:
        assert (a + b + c + 2 * a * b * c - d - x + a * b * c * d * x) ** 2 == 4 * (
            1 + a * b
        ) * (1 + a * c) * (1 + b * c) * (1 + d * x)
        assert all(edge(z, x) for z in U)
    return roots


def controls():
    for text, expected in [
        ("3/80 -132/125 -80/3", "-153439/6000"),
        ("3/80 -132/125 -155/48 -80/3", "-76/15"),
        ("33/280 77/270 384/385 2625/88", "179282364800/39748864347"),
    ]:
        U = tuple(map(Q, text.split()))
        assert all(edge(a, b) for a, b in choose(U, 2))
        one = prod(U) == 1
        zero = any(1 + a * b == 0 for a, b in choose(U, 2))
        assert one != zero
        assert interpolate(U) == {Q(expected)}
        print("product_one" if one else "zero_radicand", text, "->", expected)


def audit(xs, adj, fives, six, near):
    lookup = {x: i for i, x in enumerate(xs)}
    counts = Counter()
    reached = set()
    full = set()
    observed = set()
    by_degree = Counter()
    via = Counter()
    uniques = {3: set(), 4: set()}
    primary = {}

    def calc(ids):
        U = tuple(xs[i] for i in ids)
        return tuple(sorted(interpolate(U)))

    get = lru_cache(None)(calc)
    for F in sorted(fives):
        V = tuple(xs[i] for i in F)
        known = set.intersection(*(adj[i] for i in F))
        by_degree[len(known)] += 1
        for i in known:
            full.add(canonical(V + (xs[i],)))
        for i, j in choose(known, 2):
            assert not edge(xs[i], xs[j])
            observed.add(canonical(V + (xs[i], xs[j])))
        orig = F < tuple(sorted(i ^ 1 for i in F))
        if orig:
            counts["canonical"] += 1
        accepted = defaultdict(set)
        generated = set()
        for k in (3, 4):
            for U in choose(F, k):
                roots = get(U)
                if orig:
                    fresh = U not in uniques[k]
                    uniques[k].add(U)
                    counts["roots" + str(k)] += len(roots)
                    counts["zero in " + str(k)] += int(
                        fresh and any(xs[i] * xs[j] == -1 for i, j in choose(U, 2))
                    )
                    if k == 4:
                        counts["product one"] += int(
                            fresh and prod(xs[i] for i in U) == 1
                        )
                for x in roots:
                    if not x or x in V:
                        continue
                    generated.add(x)
                    if orig:
                        counts["routes" + str(k)] += 1
                    if not all(edge(x, xs[i]) for i in F if i not in U):
                        continue
                    # The magnitude, denominator and sign of x are unrestricted.
                    assert x in lookup, (V, x)
                    assert lookup[x] in known
                    accepted[x].add(k)
                    if orig:
                        counts["extensions" + str(k)] += 1
        primary[F] = frozenset(accepted)
        if orig:
            counts["candidate incidence"] += len(generated)
            counts["successful incidence"] += len(accepted)
            counts["some"] += bool(accepted)
            counts["two"] += int(len(accepted) == 2)
            counts["paired"] += int(len(known) == 2)
            counts["two known, fewer than two generated"] += int(
                len(known) == 2 and len(accepted) < 2
            )
            counts["two known, neither generated"] += int(
                len(known) == 2 and not accepted
            )
            for x, K in accepted.items():
                reached.add(canonical(V + (x,)))
                via[tuple(sorted(K))] += 1
    print(
        "all signed five-cliques",
        len(fives),
        "known common neighbours",
        sorted(by_degree.items()),
    )
    print("base counts", [(k, len(u)) for k, u in uniques.items()])
    print("canonical counts", dict(sorted(counts.items())))
    print("accepted by route", sorted(via.items()))
    print(
        "full sextuple classes",
        len(full),
        "seed classes",
        len(six),
        "missing",
        len(six - full),
        "additional",
        len(full - six),
    )
    print(
        "near classes",
        len(observed),
        "bank",
        len(near),
        "reached sextuples",
        len(reached),
        "unreached",
        len(full - reached),
    )
    assert full == six and observed == near and reached <= full
    assert (len(full), len(observed), len(reached)) == (4485, 92, 4479)
    assert by_degree == {0: 578, 1: 53452, 2: 184}
    assert counts["canonical"] * 2 == len(fives) == 54214
    assert counts["two known, neither generated"] == 0
    print("extensions outside the supplied vertex set: 0")
    return primary


def main(vertices, edges, census, bank):
    for path, digest in zip([vertices, edges, census, bank], DIGESTS):
        assert sha256(path.read_bytes()).hexdigest() == digest
    controls()
    universe, six, near = seeds(census, bank)
    print(
        "input universe",
        len(universe),
        "seed sextuples",
        len(six),
        "near",
        len(near),
        flush=True,
    )
    xs, adj = graph(vertices, edges, universe)
    fives = five_cliques(adj)
    primary = audit(xs, adj, fives, six, near)
    if "--extra" in sys.argv:
        import further

        further.audit(xs, adj, fives, primary)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main(*map(Path, [s for s in sys.argv[1:] if s != "--extra"]))
