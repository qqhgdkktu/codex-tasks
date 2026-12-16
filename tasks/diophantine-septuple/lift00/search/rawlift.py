import json
import sys
from pathlib import Path

from common import (
    K,
    M,
    N,
    a,
    compose,
    div,
    inputdata,
    k,
    loadR,
    mul,
    outR,
    setup,
    shape,
    size,
    sm,
    tgt,
    u,
)
from pilot import linear, selector
from raw import cover, integral, shape2, solves, square


def splitK(ps, r, s, C, c1, c2):
    _, D, T, _patches = cover(r, integral(K, C), c1)
    _, D2, T2, _p2 = cover(s, T, c2)
    print("splitK", shape(D), shape(D2), shape2(T2), flush=True)
    assert square(T2)
    base = tgt.preadjust(k, K, D, selector())
    f = linear(ps, [(r, base), (s, C / base)])
    return base * f, C / (base * f)


def lift(ps, r, U, R, S, label):
    x, y = U
    h = N(U)
    A, B = R
    D, E = S
    ref = (A * A - a * B * B + r * (D * D - a * E * E), 2 * (A * D - a * B * E))
    ref2 = (A * A - a * B * B - r * (D * D - a * E * E), 2 * (A * E - B * D))
    assert ref[0] ** 2 - r * ref[1] ** 2 == ref2[0] ** 2 - a * r * ref2[1] ** 2
    z0, z1 = div(R, S)
    ph = [
        ref,
        (A * y - B * x, D * y - E * x),
        (A * x - a * B * y, D * x - a * E * y),
        (z0, K.one()),
        (A * y + B * x, D * y + E * x),
        (A * x + a * B * y, D * x + a * E * y),
    ]
    print("Knorm", label, size(h), flush=True)
    _, D0, T, _ = cover(r, integral(K, h), ph)
    print("Kcover", shape(D0), shape2(T), flush=True)
    assert square(T)
    p, q = solves(r, h, ph)
    assert p * p - r * q * q == h
    print("split", label, size(p), flush=True)
    c1 = [(p, q), *ph]
    c2 = [(h + x * p, y * q), ref2, (a * z1, K.one())]
    C = 2 * (x + p)
    R1, R2 = splitK(ps, r, a * r, C, c1, c2)
    print("solving R1 and R2", size(R1), size(R2), flush=True)
    X, Y = solves(r, R1, c1)
    Z, W = solves(a * r, R2, c2)
    A, B, D, E = compose(a, r, x, y, p, q, K.one(), X, Y, Z, W)
    f, g = (A, B), (D, E)
    assert sm(M(f, f), mul(-r, M(g, g))) == tuple(U)
    print("done", label, size(A), flush=True)
    Path(label + ".json").write_text(json.dumps(list(map(outR, [f, g]))))
    return f, g


def run(h, which=3, more=0):
    ps = setup(h, more)
    r, s, A, B, H, D, c = inputdata(h)
    P, Q = map(loadR, json.loads(Path(f"pq{h}.json").read_text()))
    assert M(P, Q) == c
    if which & 1:
        lift(ps, r, P, H, D, f"P{h}")
    if which & 2:
        lift(ps, s, Q, sm(u, M(A, H)), M(B, D), f"Q{h}")


if __name__ == "__main__":
    run(*map(int, sys.argv[1:]))
