import json
import os
import sys
from contextlib import chdir
from pathlib import Path

from sage.all import (
    QQ,
    ZZ,
    QuadraticField,
    pari,
    prime_range,
)

root = Path(os.environ["T"])
sys.path[:0] = [
    str(root / d)
    for d in [
        "tower3457/search",
        "sixteen3457",
        "mixed3457",
        "higher3457",
        "ideals3457",
    ]
]
with chdir(root / "higher3457"):
    import generic as gn
    import lattice as L
    import targets as tgt
    from batch8 import compose as compose  # noqa: PLC0414 -- exported for rawlift after path setup
    from solvef import mm, mul, nn, ratio, sm

from octic import model

pari.allocatemem(192000000, silent=True)
D0 = root / "ideals3457"


def load(s):
    return json.loads((D0 / (s + ".json")).read_text())


d0, rad, _, _ = model(0)
k = ZZ(d0)
K = QuadraticField(k, "r")
rho = K.gen()


def im(g):
    return QQ(g[0]) + QQ(g[1]) * rho


def loadR(g):
    return tuple(im(z) for z in g)


def outR(g):
    return [list(map(str, z)) for z in g]


b, a, r2, r3 = map(im, rad)
co = {int(h): loadR(v) for h, v in load("octic")[0].items()}
tt = load("corrected")
t = loadR(tt["0-0-0"][0])
rec = load("factors")[0]
u = mul(im(rec["scale"]), loadR(rec["sol"][1]))


def M(x, y):
    return mm(a, x, y)


def N(x):
    return nn(a, x)


def div(x, y):
    return ratio(a, x, y)


def size(x):
    return max(QQ(v).height().nbits() for v in x)


def shape(J):
    return (J.norm().numerator().nbits(), J.norm().denominator().nbits())


def setup(h, more=0):
    global P
    ps = (
        set(tgt.base[1:])
        | set(k.prime_divisors())
        | set(rec["aux"])
        | set(prime_range(2, more))
    )
    for j in [0, h]:
        ps.update(z[0] for z in tt[f"0-0-{j}"][1])
    P = sorted(map(ZZ, ps))
    L.primes = lambda: P
    L.primorial.cache_clear()
    return P


def inputdata(h):
    r = {2: r2, 3: r3}[h]
    s = b * r
    A, B = co[0][:2], co[0][2:]
    H, D = co[h][:2], co[h][2:]
    assert sm(M(A, A), mul(-b, M(B, B))) == sm(M(H, H), mul(-r, M(D, D))) == u
    c = mul(2, M(t, sm(A, H)))
    return r, s, A, B, H, D, c


def baseweights(r):
    return [
        K.ideal(1),
        L.floorroot(K, K.ideal(b)),
        K.ideal(1),
        L.floorroot(K, K.ideal(r)),
    ]


def minK(zs, weights):
    F = L.floorroot(K, K.ideal(a))
    return sum((K.ideal(x) + K.ideal(y) * F) * J for (x, y), J in zip(zs, weights))


def normJ(zs, weights):
    # N of a fractional ideal generated over R by the weighted zs, away from 2 and ramified places.
    J = K.ideal(0)
    for i, (x, y) in enumerate(zs):
        for j, (u, v) in enumerate(zs[: i + 1]):
            J += K.ideal(x * u - a * y * v) * weights[i] * weights[j]
    return J


def test(h):
    ps = setup(h)
    print("k", k.factor(), "base", len(tgt.base), len(ps), "mod", k % 8)
    r, _s, A, B, H, D, c = inputdata(h)
    zs = [M(t, v) for v in [A, B, H, D]]
    ws = baseweights(r)
    J = L.off(K, normJ(zs, ws))
    m = L.off(K, minK(zs, ws))
    U = J / m**2
    print(
        "data",
        h,
        "J",
        shape(J),
        "m",
        shape(m),
        "U",
        shape(U),
        "int",
        U.is_integral(),
        "norm c",
        size(N(c)),
        flush=True,
    )
    _, P0, Z, pairs = gn.cover(a, U, zs)
    print("cover", shape(P0), shape(Z), len(pairs), flush=True)
    L.off(K, Z, True)
    sel = tgt.choose_q(k)
    W = tgt.preadjust(k, K, P0, sel)
    print("W", size(W), shape(L.off(K, K.ideal(W) / P0, True)), flush=True)


if __name__ == "__main__":
    test(2)
    test(3)
