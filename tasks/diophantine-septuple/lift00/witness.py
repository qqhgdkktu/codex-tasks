"""Check the local obstructions independently with digitwise lifts and direct evaluation."""

import json
import os
import sys
from math import gcd, isqrt
from pathlib import Path
from zipfile import ZipFile

if not __debug__:
    raise SystemExit("Assertions required")
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)
here = Path(__file__).resolve().parent
T = Path(os.environ["T"]) if "T" in os.environ else here.parent


def load(name):
    return json.loads((here / name).read_text())


with ZipFile(T / "upper3457/models-0.zip") as archive:
    field = json.loads(archive.read("0-2.json"))
assert field["l"] == 0 and field["m"] == 2


def ratio(t):
    x, _, y = str(t).partition("/")
    return int(x), int(y or 1)


def parse(u):
    return [ratio(t) for c in u for t in c]


U = [parse(load(f"U{h}.json")) for h in (2, 3)]
factors = [parse(v) for _, v in sorted(load("local-factors.json").items())]
G = [[int(x, 16) for x in row] for row in field["g"]]


def vp(x, p):
    assert x
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def lifts(p, x, y, n):
    assert 0 < y < p and not (y * y - x) % p
    t = pow(2 * y, -1, p)
    q = p
    for _ in range(1, n):
        y += q * ((x - y * y) // q * t % p)
        q *= p
    assert (y * y - x) % q == 0
    return y


def at(data, mask, j, twist=0):
    p, r, w, f, *rs = data
    assert p > 2 and all(p % q for q in range(2, isqrt(p) + 1))
    assert f in (0, 4, 8, 12) and (not f or pow(w, (p - 1) // 2, p) == p - 1)
    h = max(vp(y, p) for row in U + factors for x, y in row)
    n = h + 10
    m = p**n
    rho = lifts(p, int(field["d"]), r, n)

    def mul(pair, other):
        a, b = pair
        c, d = other
        return ((a * c + w * b * d) % m, (a * d + b * c) % m)

    def plus(pair, other):
        return ((pair[0] + other[0]) % m, (pair[1] + other[1]) % m)

    def minus(pair, other):
        return ((pair[0] - other[0]) % m, (pair[1] - other[1]) % m)

    rt = [(rho, 0)]
    for i, ((x, y), t) in enumerate(zip(field["a"], rs)):
        sq = (int(x) + rho * int(y)) % m
        inert = f >> i & 1
        z = lifts(p, sq * pow(w, -1, m) % m if inert else sq, t, n)
        if mask >> i & 1:
            z = -z
        u = (0, z) if inert else (z, 0)
        assert mul(u, u) == (sq, 0)
        rt.append(u)

    def evalpoly(row, ids):
        assert len(row) == 1 << len(ids)
        acc = (0, 0)
        for i, z in enumerate(row):
            val = (z % m, 0)
            for k, idx in enumerate(ids):
                if i >> k & 1:
                    val = mul(val, rt[idx])
            acc = plus(acc, val)
        return acc

    def val(row, l):
        num = [
            x * (p**h // gcd(p**h, y)) * pow(y // gcd(p**h, y), -1, m) % m
            for x, y in row
        ]
        return evalpoly(num, [0, 2, 1, l])

    def order(pair):
        return vp(gcd(*pair), p) - h

    a, b = [val(z, l) for z, l in zip(U, [3, 4])]
    alpha, beta = [val(z, l) for z, l in zip(factors, [3, 4])]
    C, D = evalpoly(G[j], list(range(5)))
    if not f:
        assert D == 0
    t = (C * C - w * D * D) % p if f else C % p
    assert pow(t, (p - 1) // 2, p) == p - 1
    if twist:
        v = mul((twist, 0), rt[3])
        numer = plus((1, 0), v)
        denom = minus((1, 0), v)
        assert vp(gcd(*denom), p) == 0
        a = mul(a, numer)
        b = mul(b, denom)
    return order(plus(a, b)), order(minus(a, b)), order(alpha), order(beta), t


def main():
    unram = [
        (
            [6599, 814, 1319, 4, 3232, 266, 1, 2676],
            0,
            8,
            0,
            (-1, 0),
            (4846, 2635),
            "L3",
        ),
        (
            [12041, 5742, 10844, 8, 5525, 4904, 316, 1],
            0,
            4,
            1,
            (2, 1),
            (39, 5536),
            "L2",
        ),
        (
            [1975399, 1417582, 591630, 12, 666137, 443778, 134086, 1],
            1,
            5,
            2,
            (1, 0),
            (1634971, 845511),
            "L23",
        ),
    ]
    for br, s, t, j, vals, units, label in unram:
        x = at(br, s, j)
        y = at(br, t, j)
        assert (x[-1], y[-1]) == units
        assert (x[1], y[1]) == vals and (x[1] - y[1]) % 2
        if label != "L23":
            assert (x[0], y[0]) == vals
        assert s ^ t not in (0, br[3])
        print("inert", br[0], label, "v(+),v(-),v(alpha),v(beta),residue norms", x, y)
    br = [2767, 1381, 1, 0, 1072, 1360, 1990, 617]
    for mask, j, v, u in [
        (4, 1, 1, 2115),
        (12, 0, 0, 1397),
        (10, 0, -1, 1973),
        (14, 0, 0, 1490),
        (8, 0, 0, 1523),
    ]:
        x = at(br, mask, j)
        assert x[:2] == (v, v) and x[-1] == u
        print("split", br[0], mask, j, x)
    br = [1499, 1068, 1, 0, 725, 705, 319, 147]
    x = at(br, 6, 0)
    assert x == (0, 0, 1, 0, 1130)
    print("new obstruction", br[0], 6, 0, x)


if __name__ == "__main__":
    main()
