"""Independent linear feasibility check using SageMath, pplpy, and unit gaps.

This pass generates real-valued polyhedra containing all possible integral
valuations. It forms polynomials from symmetric functions and picks the
FIRST term of minimum weight, then enumerates exactly which later terms
tie. The main entry point uses no code from the ray-splitting algorithm.
"""
from functools import lru_cache
from itertools import combinations as choose, permutations, product
from collections import Counter
import ppl
from sage.all import ZZ, PolynomialRing, prod

if not __debug__:
    raise RuntimeError("Run without -O")

V = range(7)
whole = set(V)
X = PolynomialRing(ZZ, names=tuple("abcdefg")).gens()
Y = tuple(map(ppl.Variable, V))
Poly = ppl.C_Polyhedron


def cut(p, *extra):
    q = Poly(p)
    for c in extra:
        q.add_constraint(c)
    return None if q.is_empty() else q


def sym(w, j):
    return sum(prod(t) for t in choose(w, j))


def polynomials(edges, red, cycle):
    for group in (red, edges):
        if not cycle:
            for t in group:
                q = [X[i] for i in whole-t]
                yield (sum(q)-sym(q, 5))**2-4*(1+sym(q, 2)+sym(q, 4))
        for t, u in choose(group, 2):
            if len(t ^ u) != 2:
                continue
            q = [X[i] for i in whole-t-u]
            a, b = [X[i] for i in t ^ u]
            if len(q) == 3:
                yield a+b-2*sum(q)-4*prod(q)
            else:
                s, h, k, d = (sym(q, j) for j in range(1, 5))
                yield (a+b)*(1-d)**2-2*s*(1+d)-4*k
                yield a*b*(1-d)**2-s**2+4*(1+h+d)


@lru_cache(maxsize=9000)
def initial(eq, W):
    c = Counter()
    for v, z in eq:
        c[tuple(n if t else 0 for n, t in zip(v, W))] += z
    out = []
    for e, z in c.items():
        if any(f != e and all(a*t <= b*t for a, b, t in zip(f, e, W)) for f in c):
            continue
        out.append((ppl.Linear_Expression(list(e), 0), z, e))
    return out


def check_cycle(p):
    for start, step in product(V, (-1, 1)):
        a, b, c, d, e, f, g = (Y[(start+i*step) % 7] for i in V)
        for tag, cond in [
                ("A", (a <= -1, b == -a, c == a, d == b, e == a, f == b, g >= a)),
                ("B", (a >= 1, b == a, c == -a, d >= a+1, e == -a, f >= 1-a, g == -a)),
                ("C", (d <= -1, a == -2*d, c == a, b+d >= 1, e == d, f == d, g == d))]:
            if tag == "B" and cut(p, f == a) is not None:
                continue
            region = Poly(7, "universe")
            for h in cond:
                region.add_constraint(h)
            if region.contains(p):
                return tag
    raise ArithmeticError(p)


def cells(W, equations):
    pos = [i for i in V if W[i] == 1]
    neg = [i for i in V if W[i] == -1]
    polys = []
    for eq in equations:
        d = initial(eq, W)
        if len(d) == 1 and d[0][1] % 3:
            return
        polys.append(d)
    polys.sort(key=len)
    base = Poly(7, "universe")
    for x, v in zip(Y, W):
        base.add_constraint(x*v >= 1 if v else x == 0)

    def visit(p, k, alive):
        if k == len(polys):
            for signs in alive:
                pool = [p]
                for j, v in zip(pos, signs):
                    for i in neg:
                        tests = ([Y[i]+Y[j] >= 0] if v < 0 else
                                 [Y[i]+Y[j] >= 1, Y[i]+Y[j] <= -1])
                        pool = [u for c in pool for t in tests if (u := cut(c, t)) is not None]
                yield from pool
            return
        eq = polys[k]
        for i, (l, z, e) in enumerate(eq):
            c = cut(p, *[a >= l+1 for a, _, _ in eq[:i]],
                    *[a >= l for a, _, _ in eq[i+1:]])
            if c is None:
                continue

            def extend(poly, j, terms):
                if j == len(eq):
                    ss = set()
                    for s in alive:
                        v = sum(t*prod(u**v0[h] for u, h in zip(s, pos)) for t, v0 in terms)
                        if v % 3 == 0:
                            ss.add(s)
                    if ss:
                        yield from visit(poly, k+1, ss)
                    return
                y, b, d = eq[j]
                for test, extra in [(y == l, [(b, d)]), (y >= l+1, [])]:
                    Q = cut(poly, test)
                    if Q is not None:
                        yield from extend(Q, j+1, terms+extra)
            yield from extend(c, i+1, [(z, e)])
    yield from visit(base, 0, set(product((-1, 1), repeat=len(pos))))


def encode(F):
    return [tuple((tuple(map(int, e)), int(z)) for e, z in f.dict().items()) for f in F]


def orbit_table(m, k):
    pairs, tri = list(choose(V, 2)), list(choose(V, 3))
    bad = set()
    for s in choose(V, 4):
        for f in choose(choose(s, 3), 3):
            bad.add(frozenset(f))
    for i in V:
        for v in choose(whole-{i}, 4):
            for a in choose(v, 2):
                bad.add(frozenset(tuple(sorted((i, x, y))) for x in a for y in set(v)-set(a)))

    def trans(E, p):
        return tuple(sorted(tuple(sorted(p[i] for i in t)) for t in E))

    seen, ans = set(), set()
    for E in choose(pairs, m):
        deg = [sum(i in t for t in E) for i in V]
        if deg != sorted(deg) or E in seen or any(set(choose(t, 2)) <= set(E) for t in tri):
            continue
        auto = []
        for p in permutations(V):
            if any(deg[j] != deg[p[j]] for j in V):
                continue
            new = trans(E, p)
            seen.add(new)
            if new == E:
                auto.append(p)
        T = {t for t in tri if set(choose(t, 2)).isdisjoint(E)}
        conflicts = [b for b in bad if b <= T]
        for omitted in choose(T, k):
            if not any(t.isdisjoint(omitted) for t in conflicts):
                red = T-set(omitted)
                ans.add((E, min(trans(red, p) for p in auto)))
    return sorted(ans)


def check_graphs(m, k, n):
    table = orbit_table(m, k)
    assert len(table) == n
    residual = set()
    for j, (edges, red) in enumerate(table):
        E, T = list(map(set, edges)), list(map(set, red))
        F = list(polynomials(E, T, False))
        eq = encode(F)
        for i, u in choose(V, 2):
            vals = [0]*7
            vals[i], vals[u] = 1, -1
            if all(int(f(*vals)) % 3 == 0 for f in F):
                Q = [whole-t for t in T]
                assert any(len(set.intersection(*z)) == 2 and
                           len(set.union(*z)) == 5 and not set.intersection(*z) & {i, u}
                           for z in choose(Q, 3))
                residual.add(("integral", j, i, u))
        windows = [whole-t for t in E+T]
        for w in product((1, -1, 0), repeat=7):
            if w.count(0) > 1:
                continue
            if any(sum(w[i] < 0 for i in q) == 1 or all(w[i] > 0 for i in q)
                   for q in windows):
                continue
            P = frozenset(i for i in V if w[i] < 0)
            for cell in cells(w, eq):
                a = Y[min(P)]
                for b in P:
                    assert cut(cell, Y[b] >= a+1) is None
                    assert cut(cell, Y[b] <= a-1) is None
                if len(P) == 4:
                    assert all(cut(cell, Y[i]+a <= 0) is None for i in whole-P)
                    assert {frozenset(q & P) for q in windows if len(q & P) == 2} == {
                        frozenset(pair) for pair in choose(P, 2)}
                    residual.add(("four", j, P))
                    continue
                assert len(P) == 3 and w.count(0) == 1
                u = w.index(0)
                z, = [i for i in whole-P if cut(cell, Y[i]+a <= 0) is None]
                S = whole-P-{u, z}
                for x in S:
                    assert cut(cell, Y[x]+a >= 1) is None and cut(cell, Y[x]+a <= -1) is None
                q4, q5 = [whole-t for t in T], [whole-t for t in E]
                assert len({frozenset(q & P) for q in q4 if z in q and len(q & P) == 2
                            and q & S}) >= 2
                D = [(i, f) for i in S for f in q4 if {i, u} <= f and len(f & P) == 2]
                if any(i == l and f != h for (i, f), (l, h) in choose(D, 2)):
                    residual.add(("disc", j, P, u, z))
                else:
                    assert P | {z} in q4
                    assert any(i != l and f & P != h & P and
                               f-{i} | {l, z} in q5 and h-{l} | {i, z} in q5
                               for (i, f), (l, h) in choose(D, 2))
                    residual.add(("nine", j, P, u, z))
    C = Counter(t[0] for t in residual)
    print("PPL: m", m, "orbits", n, "residual assignments", sorted(C.items()), flush=True)
    assert C == ({"four": 50, "integral": 1, "disc": 1, "nine": 3} if m == 6 else {})


if __name__ == "__main__":
    E = [{i, (i+1) % 7} for i in V]
    data = encode(polynomials(E, [], True))
    C, words = Counter(), 0
    for w in product((-1, 0, 1), repeat=7):
        if -1 not in w or w.count(0) > 1:
            continue
        if w != min(v[i:]+v[:i] for v in (w, w[::-1]) for i in V):
            continue
        words += 1
        C.update(check_cycle(c) for c in cells(w, data))
    assert words == 52 and set(C) == {"A", "B", "C"}
    print("PPL: words", words, "refined cells", sorted(C.items()), flush=True)
    for args in [(3, 10, 5), (4, 7, 5), (5, 5, 18), (6, 4, 100)]:
        check_graphs(*args)
