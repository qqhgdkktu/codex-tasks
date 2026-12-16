"""Recompute the exact conic, quartic and octic equalities using only the standard library."""

import json
import math
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from zipfile import ZipFile

if not __debug__:
    raise SystemExit("Enable assertions.")
HERE = Path(__file__).resolve().parent
U = HERE.parent / "upper3457"
A = json.loads((U / "selection.json").read_text())["fields"]
rows = json.loads((HERE / "factors.json").read_text())


def pair(p):
    return tuple(map(Q, p))


@lru_cache(None)
def model(i):
    l, m, k = A[i]
    with ZipFile(U / f"models-{l}.zip") as z:
        r = json.loads(z.read(f"{l}-{m}.json"))
    return (
        int(r["d"]),
        list(map(pair, r["a"])),
        [[int(t, 16) for t in s] for s in r["g"]],
        r["twist"] if k else [1] * 4,
    )


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def neg(x):
    return -x[0], -x[1]


def mul(x, y, d):
    return x[0] * y[0] + d * x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def norm(x, d):
    return x[0] ** 2 - d * x[1] ** 2


def sq(x):
    return (
        x > 0
        and math.isqrt(x.numerator) ** 2 == x.numerator
        and math.isqrt(x.denominator) ** 2 == x.denominator
    )


def check(i, j, r, Y):
    d, a, _, _ = model(i)
    assert (i, j) == (r["field"], r["target"])
    n, v, w, z, t = r["b"]
    b = t * v, t * w
    assert norm(b, d) == n * (t * z) ** 2 and n * t * z

    def times(x, y):
        return mul(x, y, d)

    def subnorm(x, y, c):
        return add(times(x, x), neg(times(c, times(y, y))))

    assert len(a) == len(r["sol"]) == 4
    for c, sol in zip(a, r["sol"]):
        x, y = map(pair, sol)
        assert subnorm(x, y, c) == b
    x, y = map(pair, r["sol"][1])
    T = pair(r["scale"])
    X, Y1 = times(T, x), times(T, y)
    assert norm(T, d) != 0 and subnorm(X, Y1, a[1]) == times(times(T, T), b)
    assert set(Y) == {"0", "2", "3"}
    for h in [0, 2, 3]:
        # Element A+B sqrt(a1)+(C+D sqrt(a1))sqrt(ah).
        u, v, w, r0 = map(pair, Y[str(h)])
        first = add(subnorm(u, w, a[h]), times(a[1], subnorm(v, r0, a[h])))
        half = add(times(u, v), neg(times(a[h], times(w, r0))))
        assert first == X and add(half, half) == Y1, (i, j, h, "octic equality")
    return norm(T, d) ** 2 * norm(b, d)


def main():
    q = json.loads(
        (HERE.parent / "unbounded/genus2/certificates/fast_cert.json").read_text()
    )["selmer"]["basis"][5]["coords"]
    q = list(map(int, q[:4]))
    vals = [Q(t, math.prod(q)) for t in q]
    octics = json.loads((HERE / "octic.json").read_text())
    assert len(rows) == len(octics) == 52
    for s, (r, ws) in enumerate(zip(rows, octics)):
        i, j = divmod(s, 4)
        vals[j] *= check(i, j, r, ws)
    assert all(map(sq, vals))
    print(
        "Exact rational arithmetic: 208 conics, 52 scaled quartic norms, 156 octic norms, 4 products."
    )


if __name__ == "__main__":
    main()
