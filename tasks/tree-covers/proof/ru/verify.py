"""Finite checks for RESULT.md. Python >= 3.10, no third-party imports.

This is not a formalization and does not assume the proposed theorem.
"""
from collections import Counter
from itertools import combinations, permutations, product, groupby

LIMIT = 12


def bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def adjacency(n, edges):
    g = [0] * n
    for i, j in edges:
        assert i != j and not g[i] & (1 << j)
        g[i] |= 1 << j
        g[j] |= 1 << i
    return tuple(g)


def reaches(g, target):
    seen = target & -target
    while True:
        new = seen
        for i in bits(seen):
            new |= g[i] & target
        if new == seen:
            return seen == target
        seen = new


def check_upper():
    checked = 0
    paths = [[(0, 1), (1, 2), (2, 3)], [(2, 0), (0, 3), (3, 1)]]
    for n in range(4, 15):
        if n > 4:
            for t in paths:
                t.append((0, n - 1))
            paths.append([(j, n - 1) for j in range(n - 1)])
        trees = [adjacency(n, t) for t in paths]
        assert len(trees) == n - 2
        assert all(len(t) == n - 1 for t in paths)
        assert all(reaches(g, (1 << n) - 1) for g in trees)
        for mask in range(1, 1 << n):
            assert any(reaches(g, mask) for g in trees)
            checked += 1
    print('upper n=4..14, nonempty subsets:', checked)


def canon(g):
    """Minimize the adjacency code over all degree-sorted labelings."""
    deg = lambda i: g[i].bit_count()
    blocks = [tuple(grp) for _, grp in groupby(sorted(range(len(g)), key=deg), key=deg)]
    smallest = None
    for groups in product(*(permutations(block) for block in blocks)):
        order = [v for group in groups for v in group]
        inverse = [0] * len(g)
        for j, v in enumerate(order):
            inverse[v] = j
        code = tuple(sum(1 << inverse[w] for w in bits(g[v])) for v in order)
        if smallest is None or code < smallest:
            smallest = code
    return smallest


def edge_count(g):
    return sum(row.bit_count() for row in g) // 2


def connected_shapes(limit):
    """Every connected shape can be grown by adding a nonisolated vertex.

    The rest of a graph with |V|-|E| >= 3 and no isolated vertices must
    pay at least two vertices per unit of deficit. Thus 2e-v <= limit-6
    for every component and for every connected stage of its construction.
    """
    prev = {(0,)}
    pool = []
    for v in range(2, limit - 3):
        current = set()
        for g in prev:
            e = edge_count(g)
            for neighbors in range(1, 1 << (v - 1)):
                if 2 * (e + neighbors.bit_count()) - v > limit - 6:
                    continue
                new = tuple(row | (((neighbors >> i) & 1) << (v - 1))
                            for i, row in enumerate(g)) + (neighbors,)
                current.add(canon(new))
        pool.extend(sorted(current))
        prev = current
    return pool


def free_graphs(pool, limit, start=0, g=()):
    if len(g) - edge_count(g) >= 3:
        yield g
    for i in range(start, len(pool)):
        shape = pool[i]
        if len(g) + len(shape) > limit:
            break
        new = g + tuple(x << len(g) for x in shape)
        if len(new) + 2 * max(0, 3 - len(new) + edge_count(new)) <= limit:
            yield from free_graphs(pool, limit, i, new)


def maximal(g, mask):
    """Branch on inclusion of the lowest remaining vertex and test domination."""
    def generate(left, chosen, covered):
        if not left:
            if mask & ~covered == 0:
                yield chosen
            return
        bit = left & -left
        i = bit.bit_length() - 1
        yield from generate(left ^ bit, chosen, covered)
        yield from generate(left & ~bit & ~g[i], chosen | bit, covered | g[i] | bit)
    return list(generate(mask, 0, 0))


def simultaneous(family, count):
    if count == 0:
        return True
    return all(any(all(x & y for x in grp) for y in family)
               for grp in combinations(family, min(count, len(family))))


def check_one(g, stats):
    s, e = len(g), edge_count(g)
    all_v = (1 << s) - 1
    leaves = roots = 0
    for i, row in enumerate(g):
        if row.bit_count() == 1:
            j = row.bit_length() - 1
            if g[j].bit_count() != 1 or i < j:
                leaves |= 1 << i
                roots |= 1 << j
    r = roots.bit_count()
    d = leaves.bit_count() - r
    family = maximal(g, all_v)
    assert all(x for x in family)
    core = all_v & ~leaves & ~roots
    for v in bits(roots):
        core &= ~g[v]
    t = sum((g[v] & ~leaves & ~roots).bit_count() for v in bits(roots))
    traces = maximal(g, core)
    for b in range(s - 3 - e + 1):
        k = e + b
        if d > b:
            stats['twin symmetry'] += 1
            continue
        if any(g[i] & roots for i in bits(roots)):
            assert any(all(x & y for y in family) for x in family)
            stats['cone'] += 1
            continue
        assert r >= 3 + b
        patterns = {x & roots for x in family}
        assert len(patterns) == 1 << r
        for pat in patterns:
            actual = {x & core for x in family if x & roots == pat}
            assert set(traces) <= actual
            assert all(any(a & ~b0 == 0 for b0 in traces) for a in actual)
        for x, y in combinations(family, 2):
            opposite = (x ^ y) & roots == roots
            if opposite:
                assert not x & y & ~core
            else:
                assert x & y
        # Independently test exactly how many sets need a common witness.
        needed = k // (1 << (r - 1))
        assert simultaneous(traces, needed), (g, b, needed, traces)
        # Also test the intermediate inequality (3) at its minimum required a.
        need3 = max(0, (k + 1 - 10*r + 26 + 7*b + 2*t + 3) // 4)
        assert simultaneous(traces, need3), (g, b, need3, traces)
        stats['join'] += 1


def check_graphs():
    shapes = connected_shapes(LIMIT)
    stats = Counter()
    by_n = Counter()
    for g in free_graphs(shapes, LIMIT):
        by_n[len(g)] += 1
        check_one(g, stats)
    print('simple graphs, no isolates, |E| <= |S|-3:', sorted(by_n.items()))
    print('graph/b tests:', sum(stats.values()), dict(stats))


def check_cycles():
    pairs = 0
    for p in range(5, 23, 4):
        g = adjacency(p, [(i, (i + 1) % p) for i in range(p)])
        full = (1 << p) - 1
        family = maximal(g, full)
        for i, x in enumerate(family):
            good = x | ((x << 2) & full) | (x >> (p - 2))
            good |= (x >> 2) | ((x & 3) << (p - 2))
            for y in family[i:]:
                assert y & good
                pairs += 1
    print('cycle pairs, p=5,9,13,17,21:', pairs)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so assertions are active.')
    check_upper()
    check_graphs()
    check_cycles()
    print('PASS')
