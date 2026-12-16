"""Odd residue degrees, valuation parity and octic scalars. Standard library only."""

import json
import math
import sys
from collections import defaultdict
from functools import lru_cache

from octic import HERE, model, pair, rows

if not __debug__:
    raise SystemExit("Enable assertions.")
octics = json.loads((HERE / "octic.json").read_text())
branches = json.loads((HERE / "branches.json").read_text())
conditions = defaultdict(list)
for row in branches:
    conditions[row[0]].append(tuple(row[1:]))


def valuation(x, p):
    assert x
    v = 0
    while x % p == 0:
        v += 1
        x //= p
    return v


def intpair(x):
    assert all(t.denominator == 1 for t in x)
    return tuple(map(int, x))


@lru_cache(None)
def clear(i, j, h):
    C = [x for c in octics[4 * i + j][str(h)] for x in pair(c)]
    L = math.lcm(*(x.denominator for x in C))
    return L, [int(x * L) for x in C]


@lru_cache(None)
def test(i, br, positive=False):
    p, r, *roots = br
    assert 2 < p <= 800419 and all(p % q for q in range(2, math.isqrt(p) + 1))
    d, a, g, t = model(i)
    assert 0 < r < p and (r * r - d) % p == 0 and len(roots) == len(a) == 4
    terms = [1]
    for b, y in zip(a, roots):
        u, v = intpair(b)
        assert 0 < y < p and (y * y - u - r * v) % p == 0
        terms.extend([x * y % p for x in terms])
    signs = []
    for col, f in zip(g, t):
        vals = [
            (col[2 * j] + col[2 * j + 1] * r) * u * f % p for j, u in enumerate(terms)
        ]
        signs.append(
            [
                pow(
                    sum(
                        (-x if (s & j).bit_count() % 2 else x)
                        for j, x in enumerate(vals)
                    ),
                    (p - 1) // 2,
                    p,
                )
                for s in range(16)
            ]
        )
    assert all(t[0] == 1 for t in signs)
    if positive:
        return tuple(s for s in range(16) if all(t[s] == 1 for t in signs))
    # Any zero not accompanied by a nonsquare is conservatively allowed.
    return tuple(s for s in range(16) if not any(t[s] == p - 1 for t in signs))


def newton(d, z, m):
    r = (z - (z * z - d) * pow(2 * z, -1, m)) % m
    assert (r * r - d) % m == 0
    return r


def orders(i, j, h, br):
    p, r, *roots = br
    d, a, _, _ = model(i)
    L, co = clear(i, j, h)
    n = 1
    m = p
    while True:
        n *= 2
        m *= m
        r = newton(d, r, m)
        for k in (1, h):
            x, y = intpair(a[k])
            roots[k] = newton(x + y * r, roots[k], m)
        c = [(x + r * y) % m for x, y in zip(co[::2], co[1::2])]
        ds = []
        for s in range(4):
            x = roots[1] * (-1 if s & 1 else 1)
            y = roots[h] * (-1 if s & 2 else 1)
            u = (c[0] + c[1] * x + y * (c[2] + c[3] * x)) % m
            if not u:
                break
            ds.append(valuation(u, p) - valuation(L, p))
        else:
            return ds


def inspect(i, j, h, br):
    poss = test(i, br)
    allowed = {(s >> 1 & 1) + 2 * (s >> h & 1) for s in poss}
    omitted = sorted(set(range(4)) - allowed)
    if len(omitted) < 2:
        return
    vs = orders(i, j, h, br)
    if len({vs[s] % 2 for s in omitted}) == 2:
        return omitted, vs


def search():
    out = []
    for i in range(13):
        for j in range(4):
            for h in (0, 2, 3):
                for b in conditions[i]:
                    if b[0] in rows[4 * i + j]["aux"] and inspect(i, j, h, b):
                        out.append([i, j, h, *b])
                        break
                else:
                    print("none", i, j, h)
    (HERE / "obstructions.json").write_text(
        "[\n" + ",\n".join(map(json.dumps, out)) + "\n]\n"
    )


def main():
    if sys.argv[1:] == ["--search"]:
        search()
    data = json.loads((HERE / "obstructions.json").read_text())
    assert len(data) == len({tuple(z[:3]) for z in data}) == 156
    for i, j, h, *b in data:
        assert 0 <= i < 13 and 0 <= j < 4 and h in (0, 2, 3)
        assert tuple(b) in conditions[i] and b[0] in rows[4 * i + j]["aux"]
        assert inspect(i, j, h, tuple(b)), (i, j, h)
    print("Blocked octic representatives including all K-scalars", len(data))
    print(
        "Distinct primes", len({z[3] for z in data}), "largest", max(z[3] for z in data)
    )
    i, j, h, *b = data[0]
    print(
        "Example", i, j, h, b, "forbidden slots and orders", inspect(i, j, h, tuple(b))
    )


if __name__ == "__main__":
    main()
