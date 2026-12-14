"""Exact leading-term partition for the 3-adic heptagon. Python 3.10+.

Every cell is the relative interior of the cone spanned by a finite
list of rays. All cuts use integers. Each ray carries a mask of the defining inequalities strict on it.
"""
from collections import Counter
from itertools import combinations, product
from math import gcd, prod

I = range(7)


def check(test, *msg):
    if not test:
        raise ArithmeticError(msg)


def double_fifth(a, b, q):
    """Uncollected terms of (S_i,P_i), with no division by coefficients."""
    z = [(1, ()), (-2, q), (1, q+q)]
    s = [(c, (k,)+u) for k in (a, b) for c, u in z]
    s += [(-2, (k,)+u) for k in q for u in [(), q]]
    s += [(-4, u) for u in combinations(q, 3)]
    p = [(c, (a, b)+u) for c, u in z]
    p += [(-1, (k, k)) for k in q] + [(2, u) for u in combinations(q, 2)]
    p += [(4, ()), (4, q)]
    yield s
    yield p


def vieta():
    for i in I:
        yield from double_fifth((i-1) % 7, (i+1) % 7,
                                tuple((i+j) % 7 for j in range(2, 6)))


def split(rays, weight):
    """Sign of the linear form on this relatively open cone."""
    zero, pos, neg = set(), [], []
    for r, mask in rays:
        x = sum(a*b for a, b in zip(r, weight))
        if not x:
            zero.add((r, mask))
        elif x > 0:
            pos.append((r, mask, x))
        else:
            neg.append((r, mask, x))
    if not pos or not neg:
        yield (int(bool(pos))-int(bool(neg))), rays
        return
    bit = 1 << max(mask.bit_length() for r, mask in rays)
    for (r, a, x), (s, b, y) in product(pos, neg):
        # A third ray in the smallest face containing r,s excludes adjacency.
        if any(m != a and m != b and m & (a | b) == m for _, m in rays):
            continue
        v = tuple(x*b-y*a for a, b in zip(r, s))
        g = gcd(*v)
        check(g > 0)
        zero.add((tuple(t//g for t in v), a | b))
    yield 0, tuple(sorted(zero))
    for sign, side in ((1, pos), (-1, neg)):
        yield sign, tuple(sorted(zero | {(r, m | bit) for r, m, _ in side}))


def orient(w):
    return [tuple((a+i*d) % 7 for i in I)
            for d in (1, -1) for a in I
            if (w[a], w[(a+d) % 7]) in ((-1, 1), (1, 1))]


def family(w, rays):
    """Check all rays for weak constraints, also their sum for strict ones."""
    for perm in orient(w):
        a = [tuple(r[j] for j in perm) for r in rays]
        mid = tuple(map(sum, zip(*a)))
        if mid[0] < 0 and all(p <= 0 and x == y == z == -p and p == b == c
                              and t >= p for p, x, b, y, c, z, t in a):
            return "A"
        for case in ("B+", "B-", "C"):
            def satisfies(v, strict):
                x, y, p, u, b, t, c = v
                if case == "C":
                    return (x >= strict and x == p == -2*c and
                            u == b == t == c and y+c >= strict)
                return (x >= strict and x == y == -p and p == b == c
                        and u-x >= strict and t+x >= strict
                        and (t-x if case == "B+" else x-t) >= strict)
            if satisfies(mid, 1) and all(satisfies(v, 0) for v in a):
                return case
    raise ArithmeticError(("uncovered cell", w, rays))


def solve(w, equations):
    signs = list(product(*[(-1, 1) if x > 0 else (1,) for x in w]))
    rays = tuple((tuple(w[i] if j == i else 0 for j in I), 1 << i) for i in I if w[i])
    eqs = []
    for row in equations:
        coeff = {}
        for c, mon in row:
            check(c % 3)
            e = tuple(mon.count(i) if w[i] else 0 for i in I)
            a = coeff.setdefault(e, [0]*len(signs))
            for j, s in enumerate(signs):
                a[j] += c*prod(s[i] for i in mon)
        # Discard only terms strictly dominated throughout the initial orthant.
        eqs.append([(e, tuple(a)) for e, a in coeff.items()
                    if not any(z != e and all((z[i]-e[i])*w[i] <= 0 for i in I)
                               for z in coeff)])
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
                yield from compatible(u, ok, k+1)

    def visit(r, alive, n):
        if n == len(eqs):
            yield from compatible(r, alive, 0)
            return
        terms = eqs[n]

        def advance(r0, e, a, k):
            if k == len(terms):
                ok = [j for j in alive if a[j] % 3 == 0]
                if ok:
                    yield from visit(r0, ok, n+1)
                return
            f, b = terms[k]
            for sg, u in split(r0, tuple(x-y for x, y in zip(f, e))):
                if sg < 0:
                    yield from advance(u, f, b, k+1)
                elif sg > 0:
                    yield from advance(u, e, a, k+1)
                else:
                    yield from advance(u, e, tuple(x+y for x, y in zip(a, b)), k+1)
        yield from advance(r, *terms[0], 1)
    yield from visit(rays, range(len(signs)), 0)


def main():
    words, total = 0, Counter()
    for w in product((-1, 0, 1), repeat=7):
        if -1 not in w or w.count(0) > 1:
            continue
        name = "".join("-0+"[i+1] for i in w)
        if name != min(t[i:]+t[:i] for t in (name, name[::-1]) for i in I):
            continue
        words += 1
        counts = Counter(family(w, r) for r in solve(w, vieta()))
        if counts:
            print(name, dict(sorted(counts.items())), flush=True)
            total.update(counts)
    check(words == 52 and total == {"A": 9, "B+": 3, "B-": 4, "C": 1})
    print("Covered", words, "dihedral words. Cells", dict(sorted(total.items())))


if __name__ == "__main__":
    main()
