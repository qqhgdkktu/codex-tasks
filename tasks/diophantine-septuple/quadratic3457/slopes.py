"""Recompute both slopes at other good primes without using an order table."""

import json
import math
from fractions import Fraction as Q

import kummer as k
from data import HERE, P0, P1, L, T, U, V, dE, disc, prime
from kummer import primitive, theta
from sieve import P, mul, point, sieve

from height import E0, J0, J1, J2, J3, ex, jx, mult, red

y1 = P1[1] / L
mu = json.loads((HERE / "mu.json").read_text())


def group_orders(l):
    chi = [0] + [1 if pow(i, (l - 1) // 2, l) == 1 else -1 for i in range(1, l)]
    ns = chi.index(-1)
    g = [x % l for x in k.rs]
    assert len(set(g)) == 5 and len({z % l for z in (-2673, 972, 1100)}) == 3
    e = l + 1 + sum(chi[((x + 2673) * (x - 972) * (x - 1100)) % l] for x in range(l))
    q1 = l + 1 + sum(chi[math.prod(x - w for w in g) % l] for x in range(l))
    q2 = (
        l * l
        + 1
        + sum(
            chi[math.prod((x - w) ** 2 - ns * y * y for w in g) % l]
            for x in range(l)
            for y in range(l)
        )
    )
    assert (q1 * q1 + q2) % 2 == 0
    return (q1 * q1 + q2) // 2 - l, e


def run(l, use_fixed=False, verbose=False):
    m = l * l

    def unit(t):
        return t.numerator % l and t.denominator % l

    assert all(map(unit, [V, L, T[5], y1, 53460])) and not any(
        int(r) == l for col in mu.values() for r in col
    )
    assert len({r % l for r in k.rs}) == 5 and (disc * dE) % l
    N, M = (746, 42) if use_fixed else group_orders(l)
    assert (N * M) % l

    def ll(a):
        s = red(a, m)
        assert s % l
        return ((1 - pow(s, l - 1, m)) // l) % l

    def loc(v):
        n = M if len(v) == 2 else N
        t = mult(v, n, m)
        assert not any(t[:-1])
        return ll(t[-1]) * pow(n, -2, l) % l

    def hh(v, name):
        return (
            loc(primitive(v))
            - sum(red(Q(a), l) * ll(int(q)) for q, a in mu[name].items())
        ) % l

    h0, h1, hp, hm, he = [
        hh(v, name)
        for v, name in zip([J0, J1, J2, J3, E0], ["D0", "D1", "D0+D1", "D0-D1", "E"])
    ]
    assert (hp + hm - 2 * h0 - 2 * h1) % l == 0

    def theta_log(P):
        w, z = P
        v = mult(theta(w), N + 1, m)
        w = red(w, m)
        z = red(z, m)
        i, j, x, y = [t * pow(v[1], -1, m) % m for t in v]
        assert i == 0 and j == 1 and (x - w) % l == 0 and (y - w * w) % l == 0
        s = (x - w) // l * pow(z * N, -1, l) % l
        t = ((y - w * w) // l * pow(z * N, -1, l) - w * s) % l
        return red(Q(L, V), l) * s % l, red(Q(L, V**2), l) * (t - U * s) % l

    a0, b0 = theta_log(P0)
    a1, b1 = theta_log(P1)
    det = (a0 * b1 - a1 * b0) % l
    z, x = mult(E0, M + 1, m)
    R = x * pow(z, -1, m) % m
    assert R % l == 0
    el = R // l * pow(53460 * M, -1, l) % l
    assert det * el
    A = b1 * pow(det, -1, l) % l
    B = -b0 * pow(det, -1, l) % l
    C = pow(36 * el, -1, l)
    jg = (2 * A * h0 + B * (hp - h0 - h1)) % l
    eg = 2 * C * he % l
    jl = (loc(jx(l)) - loc(jx(0))) % l
    eloc = (loc(ex(l)) - loc(ex(0))) % l
    for z in [-2, 3]:
        assert (loc(jx(z * l)) - loc(jx(0)) - z * jl) % l == 0
        assert (loc(ex(z * l)) - loc(ex(0)) - z * eloc) % l == 0
    delta = (jg - 2 * eg - jl + 2 * eloc) % l
    if verbose:
        print(
            "logs/p",
            a0,
            b0,
            a1,
            b1,
            el,
            "heights/p",
            h0,
            h1,
            hp,
            hm,
            he,
            "MW",
            A,
            B,
            C,
            flush=True,
        )
    return (l, N, M, jg, eg, jl, eloc, delta)


def fixed():
    assert tuple(mult(primitive(v), 746)[-1] for v in (J0, J1, J2, J3)) == (
        2897,
        3039,
        1183,
        3720,
    )
    assert mult(E0, 42)[-1] == 5685
    got = run(83, True, True)
    assert got == (83, 746, 42, 57, 59, 27, 27, 49)
    print("Fixed test", *got)


def repeat():
    extra = json.loads((HERE / "extra.json").read_text())
    M = sieve(extra["sieve"])
    assert len(extra["periods"]) == 39
    print("p N_J N_E global_J global_E local_J local_E obstruction")
    for s, r in extra["periods"].items():
        l = int(s)
        assert prime(l) and l >= 13 and M % (l * r) == 0
        assert mul(r, point(P, l), l) is None
        row = run(l)
        assert row[-1] != 0
        print(*row)
    print("Nonzero differences at all 39 selected primes.")


if __name__ == "__main__":
    import sys

    fixed()
    if sys.argv[1:]:
        assert sys.argv[1:] == ["--repeat"]
        repeat()
