"""Audit the candidate list by a different elimination and the original local witnesses.
Shared input with recover.py: the per-observation forms, not the elimination code.
"""

from collections import defaultdict
from math import prod
from itertools import combinations
from paths import ROOT, DATA, OLD_DATA, load
from linear import BB, groups, place_forms, old
from sage.all import QQ, ZZ, kronecker

crt = load(ROOT / "unbounded/genus2/certificates/fast_cert.json")
cand = load(DATA / "candidates.json")
W = [QQ(q) for q in crt["curve"]["quintic_roots"]]
witnesses = defaultdict(list)


def local(p, v):
    x = QQ(v)
    assert x
    if not p:
        return int(x < 0)
    n = x.valuation(p)
    u = ZZ(x.numerator().prime_to_m_part(p)) * ZZ(x.denominator().prime_to_m_part(p))
    if p == 2:
        return int({1: 0, 3: 5, 5: 4, 7: 1}[int(u % 8)] + 2 * (n % 2))
    return int(kronecker(u, p) < 0) + 2 * int(n % 2)


def flatten(p, row):
    return sum(
        a << ((1 if not p else 3 if p == 2 else 2) * i) for i, a in enumerate(row)
    )


def image(rows):
    s = {0}
    for v in rows:
        s |= {x ^ v for x in s}
    return s


for r in crt["selmer"]["local_witnesses"]:
    p = int(r["place"])
    t = QQ(r["w"])
    val = prod(t - w for w in W)
    assert not val or local(p, val) == 0
    z = [local(p, t - w if w != t else prod(w - x for x in W if x != w)) for w in W[:4]]
    witnesses[p].append(z)
for p, z in witnesses.items():
    assert len(image(flatten(p, x) for x in z)) == {0: 4, 2: 64}.get(p, 16)
assert set(witnesses) == set(crt["selmer"]["support"]) | {0}
unram = [[int(i == j) for j in range(4)] for i in range(4)]


def basis(p):
    return witnesses.get(p, unram)


def check_tests():
    signatures = defaultdict(set)
    for p in set(old) | {0}:
        B = {flatten(p, v) for v in basis(p)}
        V = [flatten(p, [local(p, x) for x in t]) for t in cand["twists"]]
        for a in range(1, 1 << (4 * (3 if p == 2 else 2 if p else 1))):
            if any((x & a).bit_count() % 2 for x in B):
                continue
            u = sum(((x & a).bit_count() % 2) << j for j, x in enumerate(V))
            if u:
                signatures[p].add(u)
        for q, a, u in cand["tests"]:
            if p == q:
                assert not any((x & a).bit_count() % 2 for x in B)
                assert u == sum(((x & a).bit_count() % 2) << j for j, x in enumerate(V))
    assert len(signatures) == 12
    sizes = [
        sum(
            len(image(v for p in places for v in signatures[p])) == 256
            for places in combinations(signatures, h)
        )
        for h in range(5, 9)
    ]
    assert sizes == [0, 0, 96, 192]
    assert len(image(c[2] for c in cand["tests"])) == 256
    print("Full-rank subsets of 5, 6, 7 and 8 active places", sizes)


def check_equations():
    tables = {m: BB[g["l"]] for m, g in groups.items()}
    offsets = {}
    n = 0
    for m, t in tables.items():
        offsets[m] = n
        n += 4 * len(t)
    assert n == 9076
    base = 0
    for m, t in tables.items():
        for i, ids in enumerate(cand["generators"][str(m)]):
            assert ids == sorted(set(ids)) and max(ids) < len(t)
            base |= sum(1 << j for j in ids) << (offsets[m] + i * len(t))

    def diff(tw):
        x = 0
        for i, y in enumerate(tw):
            a = int(y)
            for p in [-1] + sorted(old):
                if a < 0 if p == -1 else not a % p:
                    a //= p
                    for m, t in tables.items():
                        x ^= 1 << (offsets[m] + i * len(t) + t.index((p, 0)))
            assert a == 1
        return x

    changes = [diff(tw) for tw in cand["twists"]]
    grouped = defaultdict(list)
    for r in load(DATA / "extra.json") + load(OLD_DATA / "contributions.json"):
        grouped[r[0]].append(r)
    pivots = {}
    total = loc = 0

    def insert(h, x, y):
        while x:
            j = x & -x
            if j not in h:
                h[j] = x, y
                return True
            a, b = h[j]
            x, y = x ^ a, y ^ b
        return y

    for p, records in sorted(grouped.items()):
        h = {}
        L = basis(p)
        for r in records:
            m = r[1]
            for a, q, t, v in place_forms(r):
                for i in range(4):
                    total += 1
                    localrow = sum(
                        ((q & z[i]).bit_count() % 2) << j for j, z in enumerate(L)
                    )
                    localrow |= ((t >> (4 * i)) & 15) << len(L)
                    coeff = a << (offsets[m] + i * len(tables[m]))
                    y = insert(h, localrow, (coeff << 1) | ((v >> i) & 1))
                    if y is True:
                        continue
                    assert ((y >> 1) & base).bit_count() % 2 == (y & 1)
                    assert not any(((y >> 1) & x).bit_count() % 2 for x in changes)
                    assert insert(pivots, y >> 1, y & 1) in (True, 0)
        loc += len(h)
    assert (total, loc, len(pivots), n - len(pivots)) == (23288, 1386, 8921, 155)
    print(
        "Scalar rows, local pivots, global pivots, free dimension",
        total,
        loc,
        len(pivots),
        n - len(pivots),
    )
    print("Reference point and eight rational differences verified.")


if __name__ == "__main__":
    check_tests()
    check_equations()
