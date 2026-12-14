"""Enumerate minimal bad covers and partition all their 3-adic order vectors.

No search bound on rational height. The two graph-size bounds are inputs.
Usage: python3 covers.py > cells.jsonl
"""

import json
import sys
from collections import Counter
from itertools import combinations as choose
from itertools import product
from math import prod

from engine import (
    I,
    V,
    bitset,
    check,
    double_fifth,
    equations,
    forbidden_red,
    orbits,
    pairs,
    solve,
    unpack,
)

FOUR = list(map(frozenset, choose(I, 4)))
THREE = list(map(frozenset, choose(I, 3)))


def covers(E, limit=6):
    """Cover every four-set inducing <=1 edge by at least one mark."""

    def sparse(q):
        return sum(e <= q for e in E) <= 1

    targets = [s for s in FOUR if sparse(s)]
    T = [s for s in THREE if sparse(s)]
    index = {bitset(t): i for i, t in enumerate(T)}
    bad = [frozenset(index[q] for q in p) for p in forbidden_red(set(index))]
    views = [frozenset(j for j, u in enumerate(targets) if t < u) for t in T]
    active = [
        frozenset(i for i, v in enumerate(views) if j in v) for j in range(len(targets))
    ]

    def rec(needs, marks, off):
        if not needs:
            # Each mark must have a private target. Every finite cover has
            # an inclusion-minimal subcover, regardless of the other marks.
            if all(any(len(active[j] & marks) == 1 for j in views[i]) for i in marks):
                yield tuple(sorted(bitset(T[i]) for i in marks))
            return
        if len(needs) > 4 * (limit - len(marks)):
            return
        j = min(needs, key=lambda a: len(active[a] - off))
        # Branch on the first permitted mark of the chosen uncovered target.
        for i in sorted(active[j] - off, key=lambda a: (-len(views[a] & needs), a)):
            off = off | {i}
            more = marks | {i}
            if not any(b <= more for b in bad):
                yield from rec(needs - views[i], more, off)

    yield from rec(frozenset(range(len(targets))), frozenset(), frozenset())


def arrangements(m, counts):
    for edges, autos, size in orbits(m):
        counts["graphs"] += 1
        counts["labelled_graphs"] += size
        E = list(map(frozenset, edges))
        seen = set()
        for key in covers(E):
            counts["covers_on_reps"] += 1
            if key in seen:
                continue
            R = list(map(unpack, key))
            for p in autos:
                seen.add(tuple(sorted(bitset(p[a] for a in t) for t in R)))
            counts["orbits"] += 1
            counts["marks" + str(len(R))] += 1
            yield E, R


def rules(E, R):
    yield from equations(E, R)
    for t in R:
        for e in E:
            if e < t:
                # The two fifths over V-t are the uncovered vertex and zero.
                (a,) = t - e
                f = next(double_fifth(a, 7, tuple(sorted(V - t))))
                yield [(c, u) for c, u in f if 7 not in u]
    for t, u in choose(R, 2):
        if len(t & u) == 2:
            x, y = sorted(t ^ u)
            a, b, c = sorted(V - t - u)
            yield [
                (1, (x, y)),
                (-1, (a, a)),
                (-1, (b, b)),
                (-1, (c, c)),
                (2, (a, b)),
                (2, (a, c)),
                (2, (b, c)),
                (4, ()),
            ]


WORDS = [w for w in product((-1, 0, 1), repeat=7) if -1 in w and w.count(0) <= 1]


def possible(w, q):
    return sum(w[i] < 0 for i in q) != 1 and not all(w[i] > 0 for i in q)


GOOD = {
    s: {j for j, w in enumerate(WORDS) if possible(w, V - s)}
    for s in THREE + list(map(frozenset, pairs))
}


def cells(E, R):
    F = list(rules(E, R))
    for n in range(3):
        for units in choose(I, n):
            a = [0] * 7
            for j, b in zip(units, [1, -1]):
                a[j] = b
            check(
                any(sum(c * prod(a[i] for i in u) for c, u in f) % 3 for f in F),
                "integral case",
                E,
                R,
                a,
            )
    for j in sorted(set.intersection(*(GOOD[t] for t in E + R))):
        yield from solve(WORDS[j], F)


def main():
    for m in range(7):
        counts = Counter()
        for k, (E, R) in enumerate(arrangements(m, counts)):
            for rays in cells(E, R):
                counts["cells"] += 1
                print(
                    json.dumps(
                        [m, k, list(map(sorted, E)), list(map(sorted, R)), rays],
                        separators=(",", ":"),
                    )
                )
        print(m, dict(sorted(counts.items())), file=sys.stderr, flush=True)
        check(counts["orbits"] == [0, 0, 0, 0, 0, 9, 489][m])
        check(counts["cells"] == [0, 0, 0, 0, 0, 46, 607][m])


if __name__ == "__main__":
    main()
