"""Integer cone cuts and graph operations from the accompanying heptagon note."""

from itertools import combinations, permutations, product
from itertools import combinations as choose
from math import gcd, prod

I = range(7)


def check(test, *msg):
    if not test:
        raise ArithmeticError(msg)


def double_fifth(a, b, q):
    """Uncollected terms of (S_i,P_i), with no division by coefficients."""
    z = [(1, ()), (-2, q), (1, q + q)]
    s = [(c, (k,) + u) for k in (a, b) for c, u in z]
    s += [(-2, (k,) + u) for k in q for u in [(), q]]
    s += [(-4, u) for u in combinations(q, 3)]
    p = [(c, (a, b) + u) for c, u in z]
    p += [(-1, (k, k)) for k in q] + [(2, u) for u in combinations(q, 2)]
    p += [(4, ()), (4, q)]
    yield s
    yield p


def split(rays, weight):
    """Sign of the linear form on this relatively open cone."""
    zero, pos, neg = set(), [], []
    for r, mask in rays:
        x = sum(a * b for a, b in zip(r, weight))
        if not x:
            zero.add((r, mask))
        elif x > 0:
            pos.append((r, mask, x))
        else:
            neg.append((r, mask, x))
    if not pos or not neg:
        yield (int(bool(pos)) - int(bool(neg))), rays
        return
    bit = 1 << max(mask.bit_length() for r, mask in rays)
    for (r, a, x), (s, b, y) in product(pos, neg):
        # A third ray in the smallest face containing r,s excludes adjacency.
        if any(m != a and m != b and m & (a | b) == m for _, m in rays):
            continue
        v = tuple(x * b - y * a for a, b in zip(r, s))
        g = gcd(*v)
        check(g > 0)
        zero.add((tuple(t // g for t in v), a | b))
    yield 0, tuple(sorted(zero))
    for sign, side in ((1, pos), (-1, neg)):
        yield sign, tuple(sorted(zero | {(r, m | bit) for r, m, _ in side}))


def solve(w, equations):
    signs = list(product(*[(-1, 1) if x > 0 else (1,) for x in w]))
    rays = tuple((tuple(w[i] if j == i else 0 for j in I), 1 << i) for i in I if w[i])
    eqs = []
    for row in equations:
        coeff = {}
        for c, mon in row:
            check(c % 3)
            e = tuple(mon.count(i) if w[i] else 0 for i in I)
            a = coeff.setdefault(e, [0] * len(signs))
            for j, s in enumerate(signs):
                a[j] += c * prod(s[i] for i in mon)
        # Discard only terms strictly dominated throughout the initial orthant.
        eqs.append(
            [
                (e, tuple(a))
                for e, a in coeff.items()
                if not any(
                    z != e and all((z[i] - e[i]) * w[i] <= 0 for i in I) for z in coeff
                )
            ]
        )
    eqs.sort(key=len)
    pairs = [(i, j) for i in I for j in I if w[i] < 0 < w[j]]

    def compatible(r, alive, k):
        if k == len(pairs):
            yield tuple(z for z, _ in r)
            return
        i, j = pairs[k]
        for sg, u in split(r, [int(h in (i, j)) for h in I]):
            ok = [q for q in alive if (sg >= 0 if signs[q][j] < 0 else sg != 0)]
            if ok:
                yield from compatible(u, ok, k + 1)

    def visit(r, alive, n):
        if n == len(eqs):
            yield from compatible(r, alive, 0)
            return
        terms = eqs[n]

        def advance(r0, e, a, k):
            if k == len(terms):
                ok = [j for j in alive if a[j] % 3 == 0]
                if ok:
                    yield from visit(r0, ok, n + 1)
                return
            f, b = terms[k]
            for sg, u in split(r0, tuple(x - y for x, y in zip(f, e))):
                if sg < 0:
                    yield from advance(u, f, b, k + 1)
                elif sg > 0:
                    yield from advance(u, e, a, k + 1)
                else:
                    yield from advance(u, e, tuple(x + y for x, y in zip(a, b)), k + 1)

        yield from advance(r, *terms[0], 1)

    yield from visit(rays, range(len(signs)), 0)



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
        check(len(autos) * len(images) == 5040 and not images & seen)
        seen.update(images)
        yield edges, autos, len(images)


def forbidden_red(T):
    """List subfamilies which cannot be all red."""
    for q in map(bitset, choose(I, 4)):
        for t in choose([i for i in T if q & i == i], 3):
            yield set(t)
    for i in I:
        for j, k, d, e in permutations(sorted(V - {i}), 4):
            if j < k and d < e and j < d:
                f = {bitset((i, a, b)) for a in (j, k) for b in (d, e)}
                if f <= T:
                    yield f


def regular(q):
    """R4 or R5 written directly as integer monomials."""
    h = [(-4, ())] + [(1, (j, j)) for j in q]
    h += [(-2, p) for p in choose(q, 2)] + [(-4, p) for p in choose(q, 4)]
    if len(q) == 5:
        h += [(1, q + q)] + [(-2, q + (j,)) for j in q]
    return h


def equations(E, red):
    for t in E + red:
        yield regular(tuple(sorted(V - t)))
    for t, u in choose(red, 2):
        if len(t & u) == 2:
            q = tuple(sorted(V - t - u))
            yield ([(1, (j,)) for j in t ^ u] + [(-2, (j,)) for j in q] + [(-4, q)])
    for t, u in choose(E, 2):
        if t & u:
            a, b = sorted(t ^ u)
            yield from double_fifth(a, b, tuple(sorted(V - t - u)))
