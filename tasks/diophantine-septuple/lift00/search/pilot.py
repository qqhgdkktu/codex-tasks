import json
import sys
from functools import lru_cache
from pathlib import Path

from common import (
    K,
    L,
    M,
    N,
    a,
    baseweights,
    div,
    gn,
    inputdata,
    k,
    minK,
    mul,
    normJ,
    outR,
    setup,
    shape,
    size,
    t,
    tgt,
)
from sage.all import GF, ZZ, Qp, RealIntervalField, matrix, prod, vector


@lru_cache(None)
def selector():
    return tgt.choose_q(k)


@lru_cache(None)
def basis(P):
    return tuple(tgt.getbasis(k, K, set(P), selector()))


@lru_cache(None)
def sites(P):
    return [
        (p, w, int(not p or (p % 4 == 3 and (w != 0 or not k % p))))
        for p in [ZZ(0)] + list(P)
        if p != 2
        for w in tgt.places(k, p)
    ]


def ch(z, p, w):
    return tgt.char(k, p, w, tgt.primitive(z))


@lru_cache(None)
def bchars(P, p, w):
    return [ch(z, p, w) for z in basis(P)]


def hp(y, z, p, e):
    return y[0] & z[0] if not p else int(tgt.hs(y, z, e))


@lru_cache(None)
def local_base(p, w):
    if not p:
        F = RealIntervalField(200000)
        return w * F(k).sqrt()
    F = Qp(p, 70)
    if w:
        z = F(k).sqrt()
        return z if ZZ(z.residue()) % p == w % p else -z
    z = F["z"].gen()
    return F.extension(z * z - k, names="w").gen()


@lru_cache(None)
def local_root(p, w):
    z = local_base(p, w)
    return (a[0] + a[1] * z).sqrt()


def branch(z, p, w):
    x, y = z
    if not p:

        def sign(u):
            return ch(u, p, w)[0]

        if sign(x) == sign(y):
            return sign(x), 0
        return sign(x) ^ sign(N(z)), 0
    z0 = local_base(p, w)
    v = (x[0] + x[1] * z0) + local_root(p, w) * (y[0] + y[1] * z0)
    assert v and v.precision_relative() > 12, (p, w, v)
    return int(v.valuation() % 2), int(not v.unit_part().residue().is_square())


def linear(P, targets, split=False):
    P = tuple(P)
    bs = basis(P)
    rows = []
    rhs = []
    for p, w, e in sites(P):
        if split and any(ch(a, p, w)):
            continue
        for d, z in targets:
            f = ch(d, p, w)
            if not any(f):
                continue
            u = branch(z, p, w) if split else ch(z, p, w)
            rows.append([hp(f, v, p, e) for v in bchars(P, p, w)])
            rhs.append(hp(f, u, p, e))
    A = matrix(GF(2), rows)
    y = vector(GF(2), rhs)
    print(
        "system",
        A.dimensions(),
        A.rank(),
        A.augment(y.column()).rank(),
        "split",
        split,
        flush=True,
    )
    mask = A.solve_right(y)
    assert A * mask == y
    return prod([z for z, q in zip(bs, mask) if q], K.one())


def choose(h, more=0):
    ps = setup(h, more)
    r, s, A, B, H, D, c = inputdata(h)
    zs = [M(t, v) for v in [A, B, H, D]]
    ws = baseweights(r)
    J = L.off(K, normJ(zs, ws))
    m = L.off(K, minK(zs, ws))
    U = J / m**2
    _, P0, Z, _pairs = gn.cover(a, U, zs)
    L.off(K, Z, True)
    base = tgt.preadjust(k, K, P0, selector())
    q = base * linear(ps, [(a, base), (r, base), (s, N(c) / base)])
    print("q", size(q), flush=True)
    P0 = gn.solves(a, q, zs)
    print("solved R", list(map(size, P0)), flush=True)
    Js = L.off(K, minK([div(z, P0) for z in zs], ws))
    L.off(K, J / K.ideal(q), True)
    print("scalar", shape(Js), flush=True)
    w0 = tgt.preadjust(k, K, Js, selector())
    P = mul(w0, P0)
    Q = div(c, P)
    f = linear(ps, [(r, P), (s, Q)], True)
    P = mul(f, P)
    Q = div(c, P)
    assert M(P, Q) == c
    L.off(K, minK([div(z, P) for z in zs], ws), True)
    print("OK P,Q", h, list(map(size, P)), list(map(size, Q)), flush=True)
    Path(f"pq{h}.json").write_text(json.dumps(list(map(outR, [P, Q]))))
    return P, Q


if __name__ == "__main__":
    choose(*map(int, sys.argv[1:]))
