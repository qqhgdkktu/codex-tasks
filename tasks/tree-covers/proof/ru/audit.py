"""Independent finite cross-checks for RESULT.md and verify.py (Python 3.10+).

Use Burnside's formula for unlabeled simple graphs, brute-force maximal
independent sets, then rational boundary matrices of the reduced blocks.
The general proof does not depend on these checks.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb, factorial, gcd, lcm

import verify


def partitions(size, lower=1):
    if size == 0:
        yield ()
    for first in range(lower, size + 1):
        for rest in partitions(size - first, first):
            yield (first, *rest)


@lru_cache(None)
def all_graphs(n, max_edges):
    """Burnside average of the edge-generating polynomial of fixed graphs."""
    result = [0] * (max_edges + 1)
    for cycles in partitions(n):
        weight = factorial(n)
        for length, number in Counter(cycles).items():
            weight //= length**number * factorial(number)
        coeff = [1] + [0] * max_edges

        def add_orbit(length):
            for j in range(max_edges, length - 1, -1):
                coeff[j] += coeff[j - length]

        for length in cycles:
            for _ in range((length - 1) // 2):
                add_orbit(length)
            if length % 2 == 0:
                add_orbit(length // 2)
        for a, b in combinations(cycles, 2):
            for _ in range(gcd(a, b)):
                add_orbit(lcm(a, b))
        for j, count in enumerate(coeff):
            result[j] += weight * count
    assert all(value % factorial(n) == 0 for value in result)
    return tuple(value // factorial(n) for value in result)


def brute_maximal(vertices, edges):
    """Enumerate all subsets and test each one-vertex extension."""
    independent = set()
    for size in range(len(vertices) + 1):
        for choice in combinations(vertices, size):
            chosen = frozenset(choice)
            if all(not e <= chosen for e in edges):
                independent.add(chosen)
    return {s for s in independent if not any(s | {x} in independent for x in vertices - s)}


def boundary_rank(faces):
    """Sparse rational elimination. The boundary of a point is the empty face."""
    pivots = {}
    for face in faces:
        col = {face[:i] + face[i+1:]: Fraction((-1)**i) for i in range(len(face))}
        while col:
            lead = max(col)
            if lead not in pivots:
                pivots[lead] = col
                break
            base = pivots[lead]
            ratio = col[lead] / base[lead]
            for row, value in base.items():
                col[row] = col.get(row, 0) - ratio * value
                if not col[row]:
                    del col[row]
    return len(pivots)


@lru_cache(None)
def first_homology(upper):
    """Enumerate all cliques of the graph encoded by its upper adjacency lists."""
    levels = [[] for _ in range(len(upper) + 1)]

    def cliques(face, possible):
        levels[len(face)].append(face)
        for i in sorted(possible):
            cliques(face + (i,), possible & upper[i])

    cliques((), frozenset(range(len(upper))))
    ranks = [boundary_rank(faces) for faces in levels] + [0]
    betti = [len(faces) - ranks[k] - ranks[k + 1] for k, faces in enumerate(levels)]
    assert betti[0] == 0 and min(betti) >= 0
    return next((k - 1 for k, value in enumerate(betti) if value), None)


def first_degree(block):
    upper = tuple(frozenset(j for j in range(i+1, len(block)) if a & block[j])
                  for i, a in enumerate(block))
    return first_homology(upper)


def check_graph(g, counts):
    vertices = frozenset(range(len(g)))
    edges = [frozenset((i, j)) for i, j in combinations(vertices, 2) if g[i] & (1 << j)]
    neighbors = {x: frozenset(y for e in edges if x in e for y in e if y != x)
                 for x in vertices}
    family = brute_maximal(vertices, edges)
    oracle = sorted(sum(1 << x for x in f) for f in family)
    assert oracle == sorted(verify.maximal(g, (1 << len(g)) - 1))
    counts['maximal'] += len(family)
    leaves = {x for x in vertices if len(neighbors[x]) == 1
              and all(len(neighbors[y]) > 1 or x < y for y in neighbors[x])}
    supports = frozenset().union(*(neighbors[x] for x in leaves))
    outside = frozenset().union(*(neighbors[x] for x in supports))
    core = vertices - supports - outside
    for extra in range(len(g) - len(edges) - 2):
        k = len(edges) + extra
        if len(leaves) - len(supports) > extra:
            for u, v in combinations(leaves, 2):
                if neighbors[u] == neighbors[v]:
                    assert all((u in f) == (v in f) for f in family)
            counts['symmetry'] += 1
            continue
        if supports & outside:
            assert any(all(x & y for y in family) for x in family)
            counts['cone'] += 1
            continue

        # Check the retraction on the actual maximal independent sets of G.
        representatives = {}
        traces = brute_maximal(core, edges)
        for a in family:
            if a & core in traces:
                representatives[a & supports, a & core] = a
        assert len(representatives) == 2**len(supports) * len(traces)
        reduced = set(representatives.values())
        for a in family - reduced:
            assert any(all(b & c for c in family if a & c) for b in reduced)
        # Verify the join decomposition and compute the first possible degree
        # of nonzero reduced homology from the actual rational ranks.
        patterns = {a & supports for a in reduced}
        degree_plus_one = 0
        acyclic = False
        for p in patterns:
            if min(supports) not in p:
                continue
            block = sorted((a for a in reduced if a & supports in (p, supports - p)),
                           key=lambda a: (min(supports) in a, sorted(a & core)))
            assert len(block) == 2 * len(traces)
            assert all(a & b for a in block for b in reduced - set(block))
            degree = first_degree(block)
            if degree is None:
                acyclic = True
            else:
                degree_plus_one += degree + 1
            counts['blocks'] += 1
        assert acyclic or degree_plus_one > k
        counts['join'] += 1


def check_cube_symmetries():
    """Enumerate cells up to reordering the n-3 coordinates, keeping vertex labels."""
    total = 0
    twin_cells = 0
    for n in range(4, 9):
        labels = range(n)
        choices = [(i,) for i in labels] + list(combinations(labels, 2))
        number = 0
        for cell in combinations_with_replacement(choices, n - 3):
            number += 1
            occupied = {c[0] for c in cell if len(c) == 1}
            edges = [c for c in cell if len(c) == 2]
            if len(set(edges)) < len(edges):
                # Permuting two identical 1-dimensional factors reverses orientation.
                continue
            marked = set()
            adjacency = [set() for _ in labels]
            b = 0
            for u, v in edges:
                if u in occupied or v in occupied:
                    marked.update((u, v))
                    b += 1
                else:
                    adjacency[u].add(v)
                    adjacency[v].add(u)
            free = set(labels) - occupied
            assert len(free) >= len(edges) + 3
            groups = {}
            for v in free:
                if len(adjacency[v]) == 1:
                    root, = adjacency[v]
                    groups.setdefault(root, set()).add(v)
            found = False
            for root, leaves in groups.items():
                for x, y in combinations(leaves - marked, 2):
                    # Orient the two edges from root towards the leaves. Check
                    # that relabeling x,y swaps just these factors of the cube.
                    swap = {x:y, y:x}
                    mapped = [tuple(sorted(swap.get(v, v) for v in c)) for c in cell]
                    i = cell.index(tuple(sorted((root, x))))
                    j = cell.index(tuple(sorted((root, y))))
                    mapped[i], mapped[j] = mapped[j], mapped[i]
                    assert tuple(mapped) == cell
                    found = True
            if found:
                twin_cells += 1
            else:
                # A K2 contributes zero extra leaves under either convention.
                assert sum(len(group) - 1 for group in groups.values()) <= b
        assert number == comb(len(choices) + n - 4, n - 3)
        total += number
    print('Cube multisets n=4..8:', total, 'including', twin_cells, 'with clean twins and distinct edges')


def main():
    nmax = 12
    pool = verify.connected_shapes(nmax)
    graphs = list(verify.free_graphs(pool, nmax))
    assert len(set(graphs)) == len(graphs)
    actual = Counter((len(g), sum(row.bit_count() for row in g) // 2) for g in graphs)
    expected = Counter()
    for n in range(3, nmax+1):
        full = all_graphs(n, nmax-3)
        smaller = all_graphs(n-1, nmax-3)
        for e in range(n-2):
            # Removing one isolated vertex is reversible on isomorphism classes.
            expected[n, e] = full[e] - smaller[e]
    assert actual == expected
    print('Burnside by vertex and edge counts:', sum(expected.values()), 'graphs')
    counts = Counter()
    for g in graphs:
        check_graph(g, counts)
    print('Brute-force maximal independent sets:', counts['maximal'])
    print('Graph/parameter pairs:', counts['symmetry'], 'symmetry,',
          counts['cone'], 'cone,', counts['join'], 'join')
    print('Rational homology of blocks:', counts['blocks'], 'blocks,',
          first_homology.cache_info().currsize, 'ordered adjacency patterns')
    # Nonvanishing example from section 6, without splitting into blocks.
    example = [frozenset(e) for e in [(0,1), (1,2), (3,4), (5,6)]]
    assert first_degree(list(brute_maximal(frozenset(range(7)), example))) == 3
    print('P3 + 2K2: first nonzero reduced homology in degree 3')
    check_cube_symmetries()
    print('PASS')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so assertions are active.')
    main()
