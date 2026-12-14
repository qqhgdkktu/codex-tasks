"""Second check with integer valuation gaps, without quartet pruning.
This version enumerates the final minimum of each polynomial. The partition
is coarser than in ternary.py. The sets of surviving words must agree.
"""
from sage.all import ZZ, PolynomialRing, prod
import ppl
if not __debug__:
    raise RuntimeError("Run without -O")
from itertools import product, combinations
from collections import Counter
R = PolynomialRing(ZZ, names=['x%d' % i for i in range(7)])
X = R.gens()

def rows():
    for i, x in enumerate(X):
        a, b = (X[i - 1], X[(i + 1) % 7])
        U = [t for t in X if t not in [x, a, b]]
        _, s, q, w, d = [sum((prod(r) for r in combinations(U, k))) for k in range(5)]
        yield ((a + b) * (1 - d) ** 2 - 2 * s * (1 + d) - 4 * w).dict()
        yield (a * b * (1 - d) ** 2 - s ** 2 + 4 * (1 + q + d)).dict()
M = list(rows())
V = [ppl.Variable(i) for i in range(7)]
P = ppl.C_Polyhedron

def cut(p, *constraints):
    q = P(p)
    for c in constraints:
        q.add_constraint(c)
    return None if q.is_empty() else q

def test(W):
    pos = [i for i, c in enumerate(W) if c == 1]
    neg = [i for i, c in enumerate(W) if c == -1]
    base = P(7, 'universe')
    for k, x in enumerate(W):
        base.add_constraint(V[k] * x >= 1 if x else V[k] == 0)
    polys = []
    for eq in M:
        c = {}
        for v, z in eq.items():
            e = tuple((int(n) * (0 if not t else 1) for n, t in zip(v, W)))
            c[e] = c.get(e, 0) + int(z)
        eqs = []
        for e, z in c.items():
            if any((f != e and all((a * t <= b * t for a, b, t in zip(f, e, W))) for f in c)):
                continue
            eqs.append((ppl.Linear_Expression(list(e), 0), z, e))
        polys.append(eqs)
    polys.sort(key=len)
    signs = set(product((-1, 1), repeat=len(pos)))

    def check(p):
        assert len(neg) in (3, 4)
        for i in neg:
            C = cut(p, *[V[k] >= V[i] for k in neg])
            if C is None:
                continue
            for subset in combinations(neg, len(neg) - 2):
                assert cut(C, *[V[k] >= V[i] + 1 for k in subset]) is None, W
            for subset in combinations(pos, len(pos) - 1):
                assert cut(C, *[V[k] + V[i] <= -1 for k in subset]) is None, W

    def realize(p, sgs):
        for s in sgs:
            C = [p]
            for j, v in zip(pos, s):
                for i in neg:
                    tests = [V[i] + V[j] >= 0] if v < 0 else [V[i] + V[j] >= 1, V[i] + V[j] <= -1]
                    C = [d for c in C for t in tests if (d := cut(c, t)) is not None]
            for c in C:
                check(c)
                yield 1

    def solve(p, q, sgs):
        if q == len(polys):
            yield from realize(p, sgs)
            return
        eq = polys[q]
        # Choose the first minimum, and split later ties separately.
        for i, (l, z, e) in enumerate(eq):
            c = cut(p, *[a >= l + 1 for a, b, d in eq[:i]], *[a >= l for a, b, d in eq[i + 1:]])
            if c is None:
                continue

            def extend(p0, j, E):
                if j == len(eq):
                    ss = set()
                    for s in sgs:
                        v = sum((z * prod((t ** e[k] for t, k in zip(s, pos))) for z, e in E))
                        if v % 3 == 0:
                            ss.add(s)
                    if ss:
                        yield from solve(p0, q + 1, ss)
                    return
                y, b, d = eq[j]
                for con, append in [(y == l, [(b, d)]), (y >= l + 1, [])]:
                    d0 = cut(p0, con)
                    if d0 is not None:
                        yield from extend(d0, j + 1, E + append)
            yield from extend(c, i + 1, [(z, e)])
    return sum(solve(base, 0, signs))
cells = Counter()
count = 0
for word in product([-1, 0, 1], repeat=7):
    if -1 not in word or word.count(0) > 1:
        continue
    if word != min((w[i:] + w[:i] for w in (word, word[::-1]) for i in range(7))):
        continue
    count += 1
    n = test(word)
    if n:
        seq = ''.join(('-0+'[v + 1] for v in word))
        canon = min((w[i:] + w[:i] for w in (seq, seq[::-1]) for i in range(7)))
        print(canon, n, flush=True)
        cells[canon] += n
print('ALL', count, cells)
assert count == 52
assert set(cells)=={"+-+-+-0","++-+-0-","++-+-+-","+-+-+--","++-+---","+++----"}
