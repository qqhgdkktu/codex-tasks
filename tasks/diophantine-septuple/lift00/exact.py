"""Independent integer check of both norm lifts in row 0--0."""

import json
import os
import sys
from math import lcm
from pathlib import Path
from zipfile import ZipFile

if not __debug__:
    raise SystemExit("Assertions required")
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)
out = Path(__file__).resolve().parent
task = Path(os.environ["T"]) if "T" in os.environ else out.parent


def read(p):
    return json.loads(Path(p).read_text())


with ZipFile(task / "upper3457/models-0.zip") as arc:
    model = json.loads(arc.read("0-2.json"))
assert read(task / "upper3457/selection.json")["fields"][0] == [0, 2, 0]
d = int(model["d"])
b, a, r2, r3 = [tuple(map(int, t)) for t in model["a"]]
rad = {2: (d,), 4: a, 8: b, 16: r2, 32: r3}


def pad(u, n):
    assert len(u) <= n
    return tuple(u) + (0,) * (n - len(u))


def plus(x, y):
    assert len(x) == len(y)
    return tuple(i + j for i, j in zip(x, y))


def scaled(x, t):
    return tuple(i * t for i in x)


def minus(x, y):
    return plus(x, scaled(y, -1))


def times(x, y):
    n = len(x)
    assert len(y) == n
    if n == 1:
        return (x[0] * y[0],)
    if not any(x) or not any(y):
        return (0,) * n
    m = n // 2
    P = times(x[:m], y[:m])
    Q = times(x[m:], y[m:])
    M = times(plus(x[:m], x[m:]), plus(y[:m], y[m:]))
    return plus(P, times(pad(rad[n], m), Q)) + minus(minus(M, P), Q)


def norm(x):
    n = len(x)
    m = n // 2
    return minus(times(x[:m], x[:m]), times(pad(rad[n], m), times(x[m:], x[m:])))


def fraction(t):
    x, _, y = str(t).partition("/")
    return int(x), int(y or 1)


class Elem:
    def __init__(self, num, den=1):
        assert den > 0
        self.n = tuple(num)
        self.q = den

    def __add__(self, other):
        h = lcm(self.q, other.q)
        return Elem(plus(scaled(self.n, h // self.q), scaled(other.n, h // other.q)), h)

    def __sub__(self, other):
        return self + other.scale(-1)

    def __eq__(self, other):
        return scaled(self.n, other.q) == scaled(other.n, self.q)

    def __mul__(self, other):
        return Elem(times(self.n, other.n), self.q * other.q)

    def scale(self, t):
        return Elem(scaled(self.n, t), self.q)

    def norm(self):
        return Elem(norm(self.n), self.q * self.q)

    def put(self, n, at=0):
        return Elem(pad((0,) * at + self.n, n), self.q)

    def part(self, i, j):
        return Elem(self.n[i:j], self.q)


def decode(z):
    nums = [fraction(t) for pair in z for t in pair]
    den = lcm(*(q for n, q in nums))
    return Elem([n * (den // q) for n, q in nums], den)


def primitive(x):
    # The K-orbit has maximal size; the relative trace is not rational.
    n = len(x.n)
    assert x.n[1]
    assert all(any(x.n[i : i + 2]) for i in [2, 4, 8, 16] if i < n)


def verify():
    octics = read(task / "ideals3457/octic.json")[0]
    t = decode(read(task / "ideals3457/corrected.json")["0-0-0"][0])
    V = decode(octics["0"])
    W = t.put(8) * V
    U = {}
    for h, r in [(2, r2), (3, r3)]:
        rad[16] = r
        H = decode(octics[str(h)])
        P, Q = map(decode, read(out / f"pq{h}.json"))
        X, Y = map(decode, read(out / f"P{h}.json"))
        Z, D = map(decode, read(out / f"Q{h}.json"))
        c = (t * (V.part(0, 4) + H.part(0, 4))).scale(2)
        assert any(c.n) and P * Q == c
        assert X * X - Elem(r).put(4) * Y * Y == P
        assert Z * Z - Elem(times(b, r)).put(4) * D * D == Q
        lhs = (X.put(16) + Y.put(16, 8)) * (Z.put(16) + D.put(16, 12))
        rhs = t.put(16) * (V.put(16) + H.part(0, 4).put(16) + H.part(4, 8).put(16, 8))
        U[h] = decode(read(out / f"U{h}.json"))
        assert lhs * U[h] == rhs and U[h].norm() == W
        primitive(U[h])
        print(
            f"h={h}: product, both factors, construction, relative norm, degree 16 checked",
            flush=True,
        )
    rad[16] = r2
    for e in [1, -1]:
        S = (
            U[2].put(32)
            + U[3].part(0, 8).put(32).scale(e)
            + U[3].part(8, 16).put(32, 16).scale(e)
        )
        tau = S.part(0, 8).scale(2)
        assert any(tau.n) and S.norm().norm() == W * (tau * tau)
        primitive(S)
        if e == 1:
            assert S == decode(read(out / "sum.json")) and tau == decode(
                read(out / "tau.json")
            )
        print(f"sign={e}: relative norm and degree 32 checked", flush=True)


if __name__ == "__main__":
    verify()
