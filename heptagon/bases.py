"""Exhaustive reduction for the five irregular bases theorem. Python 3.10+.

Input theorem: the regular-quintuple graph is triangle-free, with <= 6 edges.
No height cutoff. All residual cells must satisfy the hypotheses of one of
the three contradictions in the paper. No expected cell is skipped.
"""
from collections import Counter
from itertools import combinations as choose, permutations, product
from math import prod
from partition import I, check, double_fifth, solve

V = frozenset(I)
pairs = list(choose(I, 2))
triples = list(choose(I, 3))


def bitset(t):
    return sum(1 << i for i in t)


def unpack(n):
    return frozenset(i for i in I if n & (1 << i))


def graph(edges):
    return sum(1 << pairs.index(tuple(sorted(e))) for e in edges)


def orbits(m):
    """Triangle-free graphs, with labelled orbit sizes."""
    forbidden = [graph(choose(t, 2)) for t in triples]
    seen = set()
    for edges in choose(pairs, m):
        key = graph(edges)
        if key in seen or any(t & key == t for t in forbidden):
            continue
        autos = []
        images = set()
        for p in permutations(I):
            h = graph((p[i], p[j]) for i, j in edges)
            if h == key:
                autos.append(p)
            images.add(h)
        check(len(autos)*len(images) == 5040 and not images & seen)
        seen.update(images)
        yield edges, autos, len(images)


def forbidden_red(T):
    """List subfamilies which cannot be all red."""
    for q in map(bitset, choose(I, 4)):
        for t in choose([i for i in T if q & i == i], 3):
            yield set(t)
    for i in I:
        for j, k, d, e in permutations(sorted(V-{i}), 4):
            if j < k and d < e and j < d:
                f = {bitset((i, a, b)) for a in (j, k) for b in (d, e)}
                if f <= T:
                    yield f


def arrangements(m, skip=4):
    graphs = labelled = subsets = marked = labelled_marked = 0
    for edges, autos, size in orbits(m):
        graphs += 1
        labelled += size
        E = list(map(frozenset, edges))
        T = {bitset(t) for t in triples if all(not e <= set(t) for e in E)}
        check(len(T) >= 10)
        bad = list(forbidden_red(T))
        seen = set()
        for exc in choose(sorted(T), skip):
            if any(not f.intersection(exc) for f in bad):
                continue
            subsets += 1
            labelled_marked += size
            if exc in seen:
                continue
            marked += 1
            for p in autos:
                seen.add(tuple(sorted(bitset(p[i] for i in unpack(x)) for x in exc)))
            yield E, list(map(unpack, sorted(T.difference(exc))))
    print("m", m, "graphs", graphs, "labelled", labelled, "subsets", subsets,
          "marked orbits", marked, "labelled marked", labelled_marked)


def regular(q):
    """R4 or R5 written directly as integer monomials."""
    h = [(-4, ())] + [(1, (j, j)) for j in q]
    h += [(-2, p) for p in choose(q, 2)] + [(-4, p) for p in choose(q, 4)]
    if len(q) == 5:
        h += [(1, q+q)] + [(-2, q+(j,)) for j in q]
    return h


def equations(E, red):
    for t in E+red:
        yield regular(tuple(sorted(V-t)))
    for t, u in choose(red, 2):
        if len(t & u) == 2:
            q = tuple(sorted(V-t-u))
            yield ([(1, (j,)) for j in t ^ u] +
                   [(-2, (j,)) for j in q] + [(-4, q)])
    for t, u in choose(E, 2):
        if t & u:
            a, b = sorted(t ^ u)
            yield from double_fifth(a, b, tuple(sorted(V-t-u)))


def integral(red, eqs):
    for n in range(3):
        for units in choose(I, n):
            vals = [0]*7
            for j, a in zip(units, [1, -1]):
                vals[j] = a
            if all(sum(c*prod(vals[i] for i in mon) for c, mon in f) % 3 == 0
                   for f in eqs):
                # Three regular quartets with fixed pair a,b inside a
                # five-set force 4ab=-3, impossible for two nonunits.
                quartets = {V-t for t in red}
                check(any(all(a | frozenset(z) in quartets for z in choose(u, 2))
                          for a in map(frozenset, choose(sorted(V-set(units)), 2))
                          for u in choose(sorted(V-a), 3)), "integral exception")
                yield "integral"


def four_poles(P, r, E, red):
    a = min(P)
    for v in r:
        check(all(v[i] == v[a] for i in P) and all(v[i]+v[a] >= 0 for i in V-P))
    check(all(sum(v[i]+v[a] for v in r) > 0 for i in V-P))
    # Every pair of poles occurs alone as the poles of a regular set.
    check(all(any(P-t == set(pair) for t in E+red) for pair in choose(P, 2)))
    return "four"


def three_poles(P, w, r, E, red):
    mid = tuple(map(sum, zip(*r)))
    h = min(P)
    M = -mid[h]
    check(w.count(0) == 1)
    u = w.index(0)
    X = frozenset(i for i in I if mid[i] == M)
    check(len(X) == 2)
    z, = V-P-X-{u}
    check(mid[z] > M)
    for v in r:
        check(all(v[i] == v[h] for i in P) and v[u] == 0 and
              all(v[i]+v[h] == 0 for i in X) and v[z]+v[h] >= 0)
    Q = {V-t for t in red}
    H = {V-e for e in E}
    pairsP = list(map(frozenset, choose(sorted(P), 2)))
    links = {a for a in pairsP if any((a | {x, z}) in Q for x in X)}
    check(len(links) >= 2)  # connected on three poles
    short = {x: {a for a in pairsP if (a | {x, u}) in Q} for x in X}
    if any(len(short[x]) >= 2 for x in X):
        return "three/discriminant"
    check(P | {z} in Q)
    x, y = sorted(X)
    check(any(a != b and (a | {y, u, z}) in H and (b | {x, u, z}) in H
              for a in short[x] for b in short[y]))
    return "three/mod9"


def reduce_marking(E, red):
    eqs = list(equations(E, red))
    yield from integral(red, eqs)
    windows = [sorted(V-t) for t in E+red]
    for w in product((-1, 0, 1), repeat=7):
        if -1 not in w or w.count(0) > 1:
            continue
        if any(sum(w[i] < 0 for i in q) == 1 or all(w[i] > 0 for i in q)
               for q in windows):
            continue
        P = frozenset(i for i in I if w[i] < 0)
        for rays in solve(w, eqs):
            if len(P) == 4:
                yield four_poles(P, rays, E, red)
            else:
                check(len(P) == 3, E, red, w)
                yield three_poles(P, w, rays, E, red)


def main():
    for m, k, n in [(3, 10, 5), (4, 7, 5), (5, 5, 18)]:
        rows = list(arrangements(m, k))
        check(len(rows) == n)
        for E, red in rows:
            check(not list(reduce_marking(E, red)), m, E, red)
        print('No cells for', m, 'edges and', k, 'unmarked triples.')
    marks = list(arrangements(6))
    check(len(marks) == 100)
    total = Counter()
    types = Counter()
    for i, (E, red) in enumerate(marks):
        counts = Counter(reduce_marking(E, red))
        types[len(red)] += 1
        if counts:
            print("Orbit", i+1, dict(sorted(counts.items())), flush=True)
            total.update(counts)
    print("Red counts", dict(sorted(types.items())))
    print("Residual tests", dict(sorted(total.items())))
    check(set(total) == {"integral", "four", "three/discriminant", "three/mod9"})
    # Optional independent verification of the overlapping-triples corollary.
    for E, red in arrangements(6, 5):
        blue = [set(t) for t in triples if all(not e <= set(t) for e in E)
                and set(t) not in red]
        check(len(blue) == 5 and any(len(a & b) == 2 for a, b in choose(blue, 2)))
    print("PASS. Each residual cell is covered by a stated contradiction.")


if __name__ == "__main__":
    main()
