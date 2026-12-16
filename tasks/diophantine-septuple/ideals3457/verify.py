"""Verify the quartic certificates without invoking the conic or approximation searches."""

import json
import math
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

from gmpy2 import legendre
from sage.all import QQ, ZZ, PolynomialRing, Qp, QuadraticField, RealIntervalField

if not __debug__:
    raise RuntimeError("Enable assertions.")
HERE = Path(__file__).resolve().parent
U = HERE.parent / "upper3457"
sys.path.insert(0, str(U))
from classes import D, S, dct, load

A = [tuple(r) for r in json.loads((U / "selection.json").read_text())["fields"]]
models = [load(l, m) for l, m, k in A]
prime = set(S)
df = {
    l: [int(p) for p in ZZ(d).prime_divisors(proof=True) if p not in prime]
    for l, d in D.items()
}
assert all(ZZ(d).is_squarefree() for d in D.values())
counts = Counter()
extra = 0


def embed_g(i, r, roots):
    terms = [r.parent().one()]
    for x in roots:
        terms.extend([v * x for v in terms])
    _, cols, twist = models[i]
    return [
        sum((int(c[2 * j]) + int(c[2 * j + 1]) * r) * v for j, v in enumerate(terms))
        * (t if A[i][2] else 1)
        for c, t in zip(cols, twist)
    ]


def check_mod(i, p, r, roots):
    assert (r * r - D[A[i][0]]) % p == 0 and 0 < r < p
    a, g, tw = models[i]
    assert len(roots) == 4
    terms = [1]
    for (u, v), z in zip(a, roots):
        assert 0 < z < p and (z * z - u - v * r) % p == 0
        terms.extend([x * z % p for x in terms])
    for c, t in zip(g, tw):
        # Direct evaluation, independent of the simultaneous sign transform.
        y = sum((c[2 * k] + r * c[2 * k + 1]) * x for k, x in enumerate(terms))
        if A[i][2]:
            y *= t
        assert legendre(y, p) == 1


def branches():
    tbl = defaultdict(set)
    rows = json.loads((HERE / "branches.json").read_text())
    primes = {p for i, p, *v in rows}
    assert all(ZZ(p).is_prime(proof=True) and p not in prime for p in primes)
    for i, p, r, *roots in rows:
        check_mod(i, p, r, roots)
        tbl[i, p, r].add(roots[1])
    assert sum(map(len, tbl.values())) == len(rows)
    print(
        "Hensel witnesses, auxiliary primes, largest",
        len(rows),
        len(primes),
        max(primes),
        flush=True,
    )
    return tbl


def sq(x, p):
    if not p:
        assert not x.contains_zero()
        return x > 0
    assert x and x.precision_relative() > 12
    return x.is_square()


def sym(x, p):
    if sq(x, p):
        return 0
    if not p:
        return 1
    if p == 2:
        assert x.parent().absolute_degree() == 1
        return 4 * int(x.valuation() % 2) + int(x.unit_part().residue(3)) // 2
    return 2 * int(x.valuation() % 2) + int(not x.unit_part().is_square())


@lru_cache(None)
def loc(l, p):
    d = D[l]
    if not p:
        r = RealIntervalField(32000 + extra)(d).sqrt()
        return [r, -r]
    P = Qp(p, (850 if p == 2 else 320 if p < 13 else 115) + extra)
    if P(d).is_square():
        z = P(d).sqrt()
        return [z, -z]
    X = PolynomialRing(P, "X").gen()
    if p == 2:
        assert d % 8 == 3
        return [P.extension((X + 1) ** 2 - d, names="w").gen() + 1]
    return [P.extension(X**2 - d, names="w").gen()]


def common(values, p):
    non = [x for x in values if not sq(x, p)]
    if not non:
        return 0, None
    assert p not in (0, 2) and all(sq(x / non[0], p) for x in non)
    return 1 + int(non[0].valuation() % 2), non[0]


def witnesses():
    spl = defaultdict(set)
    ext = defaultdict(list)
    for line in (U / "completions.log").read_text().splitlines()[:-1]:
        p, _which, l, m, k, e, j, h, b = map(int, line.split())
        i = A.index((l, m, k))
        if p == 0:
            e = int(e < 0)
        assert len(loc(l, p)) == 2
        r = loc(l, p)[e]
        a = [int(x) + r * int(y) for x, y in models[i][0]]
        H, t = common(a, p)
        assert h == H
        L = r.parent()
        if h:
            X = PolynomialRing(L, "X").gen()
            d = L(t.unit_part().residue().lift()) * p ** (h - 1)
            L = L.extension(X**2 - d, names="s")
            roots = [
                L(v.sqrt()) if sq(v, p) else L.gen() * L((v / d).sqrt()) for v in a
            ]
        else:
            roots = [v.sqrt() for v in a]
        roots = [(-x if j >> k & 1 else x) for k, x in enumerate(roots)]
        B, g = common(embed_g(i, L(r), roots), p)
        assert b == B
        key = i, p, e
        if not sq(a[1], p):
            assert h
            ext[key].append((roots[1], g))
            continue
        # The second middle root distinguishes the two quartic places.
        u = a[1].sqrt()
        if h:
            assert (roots[1] - L((-1) ** ((j >> 1) & 1) * u)).is_zero()
        vals = spl[key + (1 if j & 2 else 0,)]
        if p in (0, 2):
            assert h == b == 0
            vals.update(range(8 if p else 2))
        elif not h and not b:
            vals.update([1, 2])
        elif 1 not in (h, b):
            # In a ramified quadratic all norms of units are square units.
            # In a tower of two such steps the norm of an upper uniformizer
            # has the same class as the lower uniformizer's norm.
            vals.add(sym(-t if h else -g, p))
        elif 2 not in (h, b):
            vals.add(1)
        else:
            raise AssertionError
    return spl, ext


def places(i, j, row, local):
    l = A[i][0]
    spl, ext = local
    for p in [0] + S:
        for e, r in enumerate(loc(l, p)):
            counts["support and real K-places"] += 1
            u, v, X, Y, T = [c[0] + c[1] * r for c in row]
            # (X+Y sqrt(u)+sqrt(v))^2 = 2(X+sqrt(v))(X+Y sqrt(u)).
            if sq(v, p):
                w = v.sqrt()
                z = 2 * T * (X + w)
                if (p and (not z or z.precision_relative() < 20)) or (
                    not p and z.contains_zero()
                ):
                    z = 2 * T * (X - w)
                if sq(z, p) or sq(z * u, p):
                    counts["trivial above K"] += 1
                    continue
            assert len(loc(l, p)) == 2, (i, j, p, e)
            if sq(u, p):
                for eps in range(2):
                    q = sym(T * (X + (-1) ** eps * Y * u.sqrt()), p)
                    if not q:
                        continue
                    span = {0}
                    for h in spl[i, p, e, eps]:
                        span |= {z ^ h for z in span}
                    assert q in span, (i, j, p, e, eps, q, span)
                    counts["split nonzero R-classes"] += 1
            else:
                assert p not in (2, 0)
                for root, g in ext[i, p, e]:
                    if g is None:
                        break
                    L = root.parent()
                    W = L(T) * (L(X) + L(Y) * root)
                    c = sym(W, p)
                    f = sym(g, p)
                    h = (
                        ((c >> 1) * (f & 1))
                        ^ ((f >> 1) * (c & 1))
                        ^ (
                            (c >> 1)
                            * (f >> 1)
                            * ((int(L.residue_field().order()) - 1) // 2)
                        )
                    )
                    if not h % 2:
                        break
                else:
                    raise AssertionError((i, j, p, e))
                counts["nonsplit R-classes tested"] += 1


def away(i, j, row, qs, br):
    l = A[i][0]
    d = D[l]
    a, _b, x, y, t = row
    K = a.parent()
    # I has exponent twice the minimum valuation of the two terms.
    I = K.ideal((x * t) ** 2, a * (y * t) ** 2)
    u, v = I.basis()
    m = QQ(v[1])
    assert not u[1] and u[0] > 0 and m > 0
    n = ZZ(u[0] / m)
    den = I.norm()
    for p in df[l]:
        assert den.valuation(p) % 4 == 0
    P = ZZ(math.prod(S + df[l] + qs))
    for k in [m.numerator(), m.denominator(), n]:
        z = abs(k).prime_to_m_part(P)
        assert z.is_square() and z.sqrt().is_square(), (i, j, "ideal", z.nbits())
    for p in qs:
        assert p not in prime and d % p and legendre(d, p) == 1
        P = Qp(p, 75 + extra)
        z = P(d).sqrt()
        for root in [z, -z]:
            r = int(root.residue())
            R = br.get((i, p, r), set())
            aa, bb, xx, yy, tt = [c[0] + c[1] * root for c in row]
            assert min(z.precision_relative() for z in [aa, bb, xx, yy, tt]) > 12
            assert aa.valuation() % 2 == 0
            if not R:
                assert bb.valuation() % 2 == 0
                assert (
                    tt.valuation()
                    + min(xx.valuation(), yy.valuation() + aa.valuation() // 2)
                ) % 2 == 0, (i, j, p, r)
            else:
                assert aa.valuation() == 0 and aa.is_square()
                w = aa.sqrt()
                for s in [w, -w]:
                    g = tt * (xx + yy * s)
                    assert g and g.precision_relative() > 12
                    if g.valuation() % 2:
                        assert int(s.residue()) in R, (i, j, p, r)
                        counts["odd auxiliary R-places"] += 1
            counts["auxiliary K-places"] += 1


def checkrow(i, j, r, br, local):
    l = A[i][0]
    K = QuadraticField(ZZ(D[l]), "r")

    def key(v):
        return QQ(v[0]) + K.gen() * QQ(v[1])

    n, x, y, z, t = r["b"]
    assert z * t and x * x - D[l] * y * y == n * z * z
    assert math.gcd(x, y, z) == 1 and math.gcd(n, D[l]) == 1
    qs = r["aux"]
    assert qs == sorted(set(qs)) and all((i, p) in auxpairs for p in qs)
    rem = abs(ZZ(n * t)).prime_to_m_part(ZZ(math.prod(qs + df[l] + S)))
    assert rem == 1 and ZZ(abs(n)).is_squarefree()
    b = t * (x + y * K.gen())
    assert len(r["sol"]) == 4
    for h, (c, pair) in enumerate(zip(models[i][0], r["sol"])):
        a = key(c)
        X, Y = map(key, pair)
        assert X**2 - a * Y**2 == b, (i, j, h, "conic")
        if h == 1:
            row = a, b, X, Y, key(r["scale"])
        counts["exact conics"] += 1
    assert row[-1]
    places(i, j, row, local)
    away(i, j, row, qs, br)
    return b.norm() * row[-1].norm() ** 2


def main():
    global auxpairs
    br = branches()
    auxpairs = {(i, p) for i, p, r in br}
    local = witnesses()
    q = list(map(int, dct["basis"][5]["coords"][:4]))
    n = [QQ(1) / math.prod(q[:j] + q[j + 1 :]) for j in range(4)]
    rows = json.loads((HERE / "factors.json").read_text())
    assert len(rows) == 52
    for u, r in enumerate(rows):
        i, j = divmod(u, 4)
        assert [i, j] == [r["field"], r["target"]]
        n[j] *= checkrow(i, j, r, br, local)
        if j == 3:
            print("verified field", i, A[i], flush=True)
    assert all(x > 0 and x.is_square() for x in n)
    print("Exact product identities", len(n))
    for k in sorted(counts):
        print(k, counts[k])


if __name__ == "__main__":
    extra = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    main()
