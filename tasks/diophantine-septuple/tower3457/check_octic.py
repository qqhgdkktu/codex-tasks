"""Audit 84 octic lifts with Python fractions. No Sage or search code.
Usage: python3 -B check_octic.py octic.json [task-root]
The task root contains sixteen3457, rank3457 and unbounded.
"""

import json
import sys
from fractions import Fraction as Q
from math import isqrt, prod
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions required")
CHARTS = [(0, 47), (0, 50), (0, 38), (1, 34), (1, 37), (1, 43), (1, 42)]
ZERO = (Q(0), Q(0))


def read(path):
    def unique(pairs):
        row = dict(pairs)
        if len(row) != len(pairs):
            raise ValueError(f"duplicate JSON key in {path.name}")
        return row

    return json.loads(path.read_text(), object_pairs_hook=unique)


def pair(row):
    x, y = row
    assert isinstance(row, list) and isinstance(x, str) and isinstance(y, str)
    return Q(x), Q(y)


def add(x, y):
    if isinstance(x, tuple):
        return add(x[0], y[0]), add(x[1], y[1])
    return x + y


def scale(x, n):
    if isinstance(x, tuple):
        return scale(x[0], n), scale(x[1], n)
    return x * n


def conj(x):
    return x[0], scale(x[1], -1)


def extend(mul, d):
    """Return multiplication and norm in the algebra with generator squared d."""

    def times(x, y):
        r, s = x
        u, v = y
        return add(mul(r, u), mul(d, mul(s, v))), add(mul(r, v), mul(s, u))

    def norm(x):
        r, s = x
        return add(mul(r, r), scale(mul(d, mul(s, s)), -1))

    return times, norm


def audit(root, bundle):
    sys.path.insert(0, str(root / "sixteen3457"))
    from sections import correction  # lattice reconstruction only

    data = root / "sixteen3457/data"
    sel = read(root / "unbounded/genus2/certificates/fast_cert.json")["selmer"]
    pts = read(root / "rank3457/quadratic/twistpt.json")
    charts = read(data / "midnorm.json")["charts"]
    conic, corr = read(data / "conics.json"), read(data / "quartic.json")
    rows = read(bundle)
    assert [(z["l"], z["m"]) for z in charts] == CHARTS
    expect = {f"{m}-{j}-{i}" for _, m in CHARTS for j in range(4) for i in (1, 2, 3)}
    assert isinstance(rows, dict) and set(rows) == expect, "missing or unexpected keys"
    small = set(map(int, sel["support"]))
    ram = {
        2,
        83,
        617,
        13234170386381156402005167672137,
        72894889972573232047641185365727191,
    }
    support = small | ram | {317, 353, 433, 887}

    def delta(m, j):
        n = prod(int(r["coords"][j]) for i, r in enumerate(sel["basis"]) if m >> i & 1)
        assert n
        h = -1 if n < 0 else 1
        for p in small:
            exponent = 0
            while n % p == 0:
                n //= p
                exponent += 1
            if exponent % 2:
                h *= p
        assert isqrt(abs(n)) ** 2 == abs(n)
        return h

    targets = [delta(112, j) for j in range(4)]
    for chart in charts:
        l, m = chart["l"], chart["m"]
        k = int(pts[l]["d"])
        K, nk = extend(lambda x, y: x * y, k)
        radi = [scale(pair(r), delta(m, i)) for i, r in enumerate(pts[l]["alpha"])]
        a = radi[0]
        F, nf = extend(K, a)
        assert len(chart["items"]) == 4
        for j, rec in enumerate(chart["items"]):
            h = (int(rec["x"]), int(rec["y"]))
            assert nk(h)
            targets[j] *= nk(h)
            x, y = map(pair, conic[f"{m}-{j}-0"])
            assert nf((x, y)) == h
            t = correction(k, a, x, y, corr[str(m)][j], support)
            u = (K(t, x), K(t, y))
            assert t != ZERO and nf(u) == K(K(t, t), h)
            for i in (1, 2, 3):
                tag = f"{m}-{j}-{i}"
                b = radi[i]
                p, q = map(pair, conic[tag])
                assert extend(K, b)[1]((p, q)) == h, tag
                X, Y, Z, W = map(pair, rows[tag])
                assert ZERO not in (X, Y, Z, W), tag
                c = scale(K(t, add(x, p)), 2)
                assert nk(c), tag
                # Pairs over F, with second component multiplying sqrt(b).
                L, nl = extend(F, (b, ZERO))
                den = L(((X, ZERO), (Y, ZERO)), ((Z, ZERO), (ZERO, W)))
                num = (add(u, (K(t, p), ZERO)), (K(t, q), ZERO))
                assert nl(den) == (c, ZERO), (tag, "norm product")
                # Divide in L by multiplying by the conjugate, then by c^{-1}.
                inv_c = scale(conj(c), 1 / nk(c))
                w = tuple(F(z, (inv_c, ZERO)) for z in L(num, conj(den)))
                assert L(w, den) == num and nl(w) == u, (tag, "octic lift")
        print(f"mask {m}: 4 quartic inputs, 12 octic lifts", flush=True)
    assert all(v > 0 and isqrt(v) ** 2 == v for v in targets)
    print(
        "4 rational targets, 112 conic identities, 28 quartic inputs, 84 exact octic norms"
    )


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        raise SystemExit(__doc__)
    root = (
        Path(sys.argv[2]) if len(sys.argv) == 3 else Path(__file__).resolve().parents[1]
    )
    audit(root.resolve(), Path(sys.argv[1]))
