"""Norm solver over K(sqrt(a)) by another descent to K."""

import targets as t
from splitk import *
from batch8 import compose
from pathlib import Path

data = Path(__file__).resolve().parents[1] / "data"
octic = t.read(data / "octic.json")
multipliers = t.read(data / "multipliers.json")


def mm(a, x, y):
    return x[0] * y[0] + a * x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def nn(a, x):
    return x[0] * x[0] - a * x[1] * x[1]


def sm(x, y):
    return x[0] + y[0], x[1] + y[1]


def mul(c, y):
    return c * y[0], c * y[1]


def conj(y):
    return y[0], -y[1]


def ratio(a, x, y):
    return mul(1 / nn(a, y), mm(a, x, conj(y)))


def bits(x):
    return max(ZZ(v).nbits() for v in t.primitive(x))


def witness(m, j, i):
    k, K, P, sel, bs = prep(m)
    al = [
        v * w
        for v, w in zip(t.alpha_at(0 if k == t.d else 1, K.gen())[:4], t.row(m)[:4])
    ]
    a, b, r = al[0], al[1], al[i]
    x, y = t.getroot(K, m, j, 0)
    T = t.correction(k, K, a, x, y, m, j)
    u = mul(T, (x, y))

    def w(h):
        p, q = t.getroot(K, m, j, h)
        zz = [t.im(K, pair) for pair in octic[t.tag(m, j, h)]]
        A, B, C, D = compose(a, al[h], x, y, p, q, T, *zz)
        return (A, B), (C, D)

    A, B = w(1)
    P, Q = w(i)
    z = [t.im(K, g) for g in multipliers[t.tag(m, j, 1)]]
    C = mul(2, mm(a, z, sm(A, P)))
    return a, b, r, u, A, B, P, Q, z, C


def fsolve(m, a, r, U, R, S, label=""):
    # solve f^2-rg^2=U, given a modular certificate pair (R,S).
    k, K, P, sel, bs = prep(m)
    x, y = U
    h = nn(a, U)
    A, B = R
    D, E = S
    ref = (A * A - a * B * B + r * (D * D - a * E * E), 2 * (A * D - a * B * E))
    ref2 = (A * A - a * B * B - r * (D * D - a * E * E), 2 * (A * E - B * D))
    assert ref[0] ** 2 - r * ref[1] ** 2 == ref2[0] ** 2 - a * r * ref2[1] ** 2
    z0, z1 = ratio(a, R, S)
    ph = [
        ref,
        (A * y - B * x, D * y - E * x),
        (A * x - a * B * y, D * x - a * E * y),
        (z0, K.one()),
    ]
    print("Knorm", label, bits(h), flush=True)
    p, q = solves(r, h, ph)
    assert p * p - r * q * q == h
    print("split", label, bits(p), flush=True)
    c1 = [(p, q), ref, (z0, K.one()), *ph[1:3]]
    c2 = [(h + x * p, y * q), ref2, (a * z1, K.one())]
    C = 2 * (x + p)
    R1, R2 = split(m, r, a * r, C, c1, c2)
    print("solving R1 and R2", bits(R1), bits(R2), flush=True)
    X, Y = solves(r, R1, c1)
    Z, W = solves(a * r, R2, c2)
    A, B, D, E = compose(a, r, x, y, p, q, K.one(), X, Y, Z, W)
    f, g = (A, B), (D, E)
    assert sm(mm(a, f, f), mul(-r, mm(a, g, g))) == tuple(U)
    print("done", label, bits(A), flush=True)
    return f, g
