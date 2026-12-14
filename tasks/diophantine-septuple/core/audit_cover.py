"""Second enumeration and exact coverage check for the common-triple theorem.

Use the heptagon note from the archive (prior/) or the repository.
Pass cells.jsonl to SageMath's Python with pplpy and assertions enabled.
This script uses heptagon/audit.py for a first-minimum decomposition, but
does not import the primary enumeration, ray cuts or local verifier.

Independent representatives are ordered by nondecreasing degree. Move
the claimed rays to these representatives and subtract the relative
interiors of the cones from each polyhedron of possible orders. Unit gaps
are valid because every order of a nonzero rational is an integer.
"""

import json
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import chain, product
from itertools import combinations as cb
from itertools import permutations as pm
from math import prod
from pathlib import Path

import ppl

if not __debug__:
    raise SystemExit("Run without -O")

root = Path(__file__).resolve().parents[1]
support = root / "prior" / "heptagon"
if not (support / "audit.py").is_file():
    support = root / "heptagon"
assert (support / "audit.py").is_file()
sys.path.insert(0, str(support))
from audit import Poly, X, cells, cut, encode, sym

I = frozenset(range(7))
E = list(cb(range(7), 2))
quad = list(cb(range(7), 4))


@lru_cache(None)
def degree_permutations(degs):
    groups = [[i for i in range(7) if degs[i] == d] for d in sorted(set(degs))]
    res = []
    for ordered in product(*(pm(g) for g in groups)):
        p = [-1] * 7
        for n, i in enumerate(chain(*ordered)):
            p[i] = n
        res.append(p)
    return res


def transform(fam, p):
    return tuple(sorted(tuple(sorted(p[a] for a in u)) for u in fam))


def labelled(E, R):
    deg = tuple(sum(i in j for j in E) for i in range(7))
    return min(
        ((transform(E, p), transform(R, p)), p) for p in degree_permutations(deg)
    )


def canonical(E, R):
    return labelled(E, R)[0]


def goodlinks(R):
    """Every vertex link must have neither a triangle nor a four-cycle."""
    for i in I:
        links = [set(t) - {i} for t in R if i in t]
        nb = [set() for _ in I]
        for x, y in links:
            nb[x].add(y)
            nb[y].add(x)
        for x, y in E:
            u = nb[x] & nb[y]
            if len(u) > 1 or (u and y in nb[x]):
                return False
    return True


def allcovers(G):
    """Branch on all four marks of the first remaining target, then deduplicate."""
    holes = [q for q in quad if sum(e in G for e in cb(q, 2)) <= 1]
    sub = [frozenset(cb(q, 3)) for q in holes]

    def walk(R, remains):
        if not remains:
            if all(
                any(t in sub[j] and len(sub[j] & R) == 1 for j in range(len(holes)))
                for t in R
            ) and goodlinks(R):
                yield tuple(sorted(R))
            return
        if len(remains) > 4 * (6 - len(R)):
            return
        for t in sub[remains[0]]:
            yield from walk(R | {t}, [j for j in remains if t not in sub[j]])

    return set(walk(frozenset(), list(range(len(holes)))))


def graphs(m):
    count = 0
    reps = set()
    for ge in cb(E, m):
        nb = [set() for _ in I]
        for x, y in ge:
            if nb[x] & nb[y]:
                break
            nb[x].add(y)
            nb[y].add(x)
        else:
            count += 1
            if sorted(map(len, nb)) == list(map(len, nb)):
                reps.add(canonical(ge, ())[0])
    return count, reps


def representatives():
    result = []
    for m in range(7):
        n, graph_set = graphs(m)
        reps = set()
        covers = 0
        for g in graph_set:
            cov = allcovers(g)
            covers += len(cov)
            reps.update(canonical(g, r) for r in cov)
        print(
            m,
            "labelled graphs",
            n,
            "graph classes",
            len(graph_set),
            "covers on representatives",
            covers,
            "classes",
            len(reps),
            "sizes",
            dict(Counter(len(b) for a, b in reps)),
            flush=True,
        )
        assert len(reps) == [0, 0, 0, 0, 0, 9, 489][m]
        result.extend(sorted(reps))
    return result


X = X + (0,)
J = I | {7}


@lru_cache(None)
def regular(q):
    z = [X[i] for i in q]
    return (sum(z) - sym(z, 5)) ** 2 - 4 * (1 + sym(z, 2) + sym(z, 4))


@lru_cache(None)
def vieta(Q, a, b):
    v = [X[i] for i in Q]
    s, h, j, d = (sym(v, t) for t in range(1, 5))
    return (X[a] + X[b]) * (1 - d) ** 2 - 2 * s * (1 + d) - 4 * j, X[a] * X[b] * (
        1 - d
    ) ** 2 - s**2 + 4 * (1 + h + d)


def polynomials(E, R):
    sets = [I - set(e) for e in E] + [J - set(t) for t in R]
    for q in sets:
        yield regular(q)
    for u, v in cb(sets, 2):
        if len(u & v) == 4:
            yield from vieta(u & v, *sorted(u ^ v))


@lru_cache(None)
def encode1(f):
    return encode([f])[0]


def cone(rays):
    """An equation stays an equation; each facet inequality becomes strict."""
    c = Poly(7, "empty")
    c.add_generator(ppl.point(ppl.Linear_Expression([0] * 7, 0)))
    for r in rays:
        c.add_generator(ppl.ray(ppl.Linear_Expression(r, 0)))
    return [
        (ppl.Linear_Expression([int(z) for z in h.coefficients()], 0), h.is_equality())
        for h in c.minimized_constraints()
    ]


def missing(p, con):
    # integer tests suffice; a hypothetical rational valuation has integer coordinates
    for a, eq in con:
        for alt in [a <= -1, a >= 1] if eq else [a <= 0]:
            t = cut(p, alt)
            if t is not None:
                yield t
        p = cut(p, a == 0 if eq else a >= 1)
        if p is None:
            break


def covered(p, items):
    """Exclude a witness outside every declared cone, without assuming disjointness."""
    if not items:
        raise ValueError((p, p.minimized_constraints()))
    for t in missing(p, items[0]):
        covered(t, items[1:])


def sign(x):
    return (x > 0) - (x < 0)


def read_cones(path, reps):
    claimed = defaultdict(list)
    keys = set(reps)
    count = 0
    with path.open() as f:
        for m, _, e, r, rays in map(json.loads, f):
            key, perm = labelled(e, r)
            assert m == len(e) and key in keys
            assert rays and all(len(row) == 7 for row in rays)
            inv = [perm.index(i) for i in range(7)]
            moved = [[row[i] for i in inv] for row in rays]
            word = tuple(map(sign, map(sum, zip(*moved))))
            claimed[key, word].append(cone(moved))
            count += 1
    assert count == 653
    return claimed


def check_integral(eq):
    for n in range(3):
        for units in cb(range(7), n):
            v = [0] * 7
            for i, t in zip(units, [1, -1]):
                v[i] = t
            assert any(
                sum(z * prod(v[i] ** h for i, h in enumerate(exp)) for exp, z in row)
                % 3
                for row in eq
            )


def main(path):
    allarr = representatives()
    claimed = read_cones(path, allarr)
    words = [w for w in product((-1, 1, 0), repeat=7) if -1 in w and w.count(0) <= 1]
    result = Counter()
    for E, R in allarr:
        eq = [encode1(f) for f in set(polynomials(E, R))]
        check_integral(eq)
        sets = [I - set(t) for t in E + R]
        for w in words:
            if any(
                sum(w[i] < 0 for i in q) == 1 or all(w[i] > 0 for i in q) for q in sets
            ):
                continue
            result["tested_words"] += 1
            for p in cells(w, eq):
                result["refined"] += 1
                covered(p, claimed[(E, R), w])
        result["arrangements"] += 1
        if result["arrangements"] % 100 == 0:
            print(result, flush=True)
    print(result, flush=True)
    assert result["arrangements"] == 498 and result["tested_words"] == 70014
    print("Every residual polyhedron is covered on integer order vectors.")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
