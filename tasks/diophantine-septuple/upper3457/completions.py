"""Check the local images for thirteen fields, independent of the search algorithm."""

from batch import HERE, labels
from classes import load, D, S
from sage.all import Qp, RealIntervalField, PolynomialRing
from functools import lru_cache
from math import gcd
import json, sys

models = lru_cache(None)(load)


def upper(g, k, tw, r, roots):
    terms = [r.parent().one()]
    for x in roots:
        terms += [z * x for z in terms]
    # Simultaneously evaluate all 16 choices of signs for the middle roots.
    cols = []
    for y, c in zip(tw, g):
        t = [(int(u) + r * int(v)) * z for u, v, z in zip(c[::2], c[1::2], terms)]
        for h in (1, 2, 4, 8):
            for j in range(16):
                if not j & h:
                    t[j], t[j ^ h] = t[j] + t[j ^ h], t[j] - t[j ^ h]
        cols.append([v * (y if k else 1) for v in t])
    return zip(*cols)


def real(l, m, k):
    a, g, tw = models(l, m)
    d = RealIntervalField(32000)(D[l]).sqrt()
    for r in (d, -d):
        v = [int(x) + r * int(y) for x, y in a]
        if all(x > 0 for x in v):
            for j, w in enumerate(upper(g, k, tw, r, [x.sqrt() for x in v])):
                if all(t > 0 for t in w):
                    return 1 if r > 0 else -1, j, 0, 0
    raise AssertionError("missing real place")


def code(x):
    assert x and x.precision_relative() > 12
    if x.is_square():
        return 0
    return 2 if x.valuation() % 2 else 1


def branch(p, col, f, extra):
    l, m, k = f
    a, g, tw = models(l, m)
    P = Qp(p, (850 if p == 2 else 320 if p < 13 else 115) + extra)
    assert P(D[l]).is_square()
    d = P(D[l]).sqrt()
    for e, r in enumerate([d, -d]):
        vals = [int(x) + int(y) * r for x, y in a]
        if p == 2 and not all(code(x) == 0 for x in vals):
            continue
        ns = [x for x in vals if code(x)]
        h = 0
        if ns:
            t = ns[0]
            h = code(t)
            if h != col + 1 or any(code(x / t) for x in ns):
                continue
            u = t.unit_part().residue().lift()
            b = P(u) * p ** (h - 1)
            assert not code(t / b)
            X = PolynomialRing(P, "X").gen()
            L = P.extension(X**2 - b, names="s")
            roots = [
                L(x.sqrt()) if not code(x) else L.gen() * L((x / b).sqrt())
                for x in vals
            ]
        else:
            L = P
            roots = [x.sqrt() for x in vals]
        for j, w in enumerate(upper(g, k, tw, L(r), roots)):
            ww = [x for x in w if code(x)]
            if not ww:
                return e, j, h, 0
            if p == 2:
                continue
            b0 = code(ww[0])
            if b0 == col + 1 and all(not code(x / ww[0]) for x in ww):
                return e, j, h, b0
    raise AssertionError((p, col, f))


def main():
    sg = json.loads((HERE / "selection.json").read_text())
    ids = set(map(tuple, sg["fields"]))
    assert len(ids) == 13 and all(
        (l, m) in labels() and k in (0, 16) for l, m, k in ids
    )
    assert set(l for l, m, k in ids) == set(D) and gcd(*D.values()) == 1
    want = {(p, 0) for p in S + [0]} | {(p, 1) for p in S if p not in (2, 106207)}
    assert len(sg["places"]) == len(want)
    for p, col, f in sg["places"]:
        want.remove((p, col))
        assert tuple(f) in ids
        extra = int(sys.argv[1]) if len(sys.argv) > 1 else 0
        witness = branch(p, col, f, extra) if p else real(*f)
        print(p, col, *f, *witness, flush=True)
    assert not want
    print("All 13 fields verified at 72 finite places and infinity.")


if __name__ == "__main__":
    main()
