"""Simultaneous Hilbert symbols for a product of two norms over K."""

import targets as t
from generic import *
from sage.all import GF
import lattice


def configure(m):
    supp = prep(m)[2]
    lattice.primes = lambda: sorted(map(ZZ, supp))
    lattice.primorial.cache_clear()


@lru_cache(None)
def prep(m):
    group = next(z for z in t.mid["charts"] if z["m"] == m)
    k = (t.d, t.e)[group["l"]]
    K = t.QuadraticField(k, "r")
    supp = t.support(group)
    sel = t.choose_q(k)
    return k, K, supp, sel, t.getbasis(k, K, supp, sel)


@lru_cache(None)
def places(m):
    k, K, P, sel, bs = prep(m)
    return [
        (p, w, int(not p or (p % 4 == 3 and (w != 0 or not k % p))))
        for p in [0] + sorted(P - {ZZ(2)})
        for w in t.places(k, p)
    ]


@lru_cache(None)
def bchars(m, p, w):
    k, K, P, sel, bs = prep(m)
    return [t.char(k, p, w, t.primitive(z)) for z in bs]


@lru_cache(None)
def sysmat(m, r, s):
    k, K, P, sel, bs = prep(m)
    M = []
    data = []
    for p, w, e in places(m):
        for i, v in enumerate([r, s]):
            x = t.char(k, p, w, t.primitive(v))
            if not any(x):
                continue
            M.append([t.hs(x, y, e) for y in bchars(m, p, w)])
            data.append((i, p, w, e, x))
    return matrix(GF(2), M), data


def split(m, r, s, C, c1, c2):
    k, K, P, sel, bs = prep(m)
    A, D, T, patches = cover(r, integral(K, C), c1)
    B, D2, T2, p2 = cover(s, T, c2)
    off(K, T2, True)
    R0 = t.preadjust(k, K, D, sel)
    v = [t.primitive(z) for z in [R0, C / R0]]
    M, rows = sysmat(m, r, s)
    rhs = vector(GF(2), [t.hs(x, t.char(k, p, w, v[i]), e) for i, p, w, e, x in rows])
    print(
        "hilbert-K",
        m,
        M.dimensions(),
        M.rank(),
        M.augment(rhs.column()).rank(),
        flush=True,
    )
    z = M.solve_right(rhs)
    assert M * z == rhs
    R = R0 * prod(v for v, f in zip(bs, z) if f)
    return R, C / R
