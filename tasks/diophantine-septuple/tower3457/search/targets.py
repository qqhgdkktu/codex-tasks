"""Split each octic norm into two quadratic norms over K, via exact Hilbert conditions."""

import json
import operator
from functools import lru_cache, reduce
from pathlib import Path

from localpoints import alpha_at as alpha_at  # noqa: PLC0414 -- public API for the split solvers
from localpoints import d as d  # noqa: PLC0414 -- public API for the split solvers
from localpoints import e as e  # noqa: PLC0414 -- public API for the split solvers
from midextended import choose_q, extra_basis
from midnorm import normbs
from quartic import adjustlattice, base, outside
from rational import row as row  # noqa: PLC0414 -- public API for the split solvers
from sage.all import (
    QQ,
    ZZ,
    Mod,
    diagonal_matrix,
    gcd,
    kronecker_symbol,
    matrix,
    pari,
    vector,
)

# These names are also part of the interface used by splitk and solvef.
from sage.all import QuadraticField as QuadraticField  # noqa: PLC0414 -- public API for the split solvers

if not __debug__:
    raise RuntimeError("Enable assertions")
here = Path(__file__).resolve().parent
root = here.parents[1] / "sixteen3457/data"


def read(f):
    return json.loads(f.read_text())


mid = read(root / "midnorm.json")
cor = read(root / "quartic.json")
cons = read(root / "conics.json")
raw = read(here / "primes.json")
Pmax = set(map(ZZ, mid["P"][1:] + reduce(operator.iadd, raw["inert"], [])))


def im(K, z):
    return QQ(z[0]) + K.gen() * QQ(z[1])


def out(z):
    return [str(z[0]), str(z[1])]


def tag(m, j, i):
    return f"{m}-{j}-{i}"


def getroot(K, m, j, i):
    return tuple(im(K, z) for z in cons[tag(m, j, i)])


def correction(k, K, a, x, y, m, j):
    B, L, ti, _G = adjustlattice(k, K, a, x, y)
    f, v1, v2, w = map(ZZ, cor[str(m)][j]["pre"])
    z = B.transpose() * vector(ZZ, [v1, v2])
    t = (z[0] + K.gen() * z[1]) / L
    assert t.norm() * L**2 == f * ti * w * w
    for X, Y, _, _ in [list(map(ZZ, w)) for w in cor[str(m)][j]["terms"]]:
        t *= X + Y * K.gen()
    return t


def off(K, J, M, root=False):
    u, v = J.basis()
    m = QQ(v[1])
    assert not u[1] and u[0] > 0 and m > 0
    n = ZZ(u[0] / m)
    f = ZZ(v[0] / m)
    assert (f * f - ZZ(K.gen() ** 2)) % n == 0
    m = QQ((m.numerator().prime_to_m_part(M), m.denominator().prime_to_m_part(M)))
    n = n.prime_to_m_part(M)
    if root:
        assert n.is_square() and m.is_square()
        m = m.sqrt()
        n = n.sqrt()
    return K.ideal(m * n, m * ((f % n) + K.gen()))


def preadjust(k, K, J, select):
    A = matrix(QQ, [list(z) for z in J.basis()])
    L = A.denominator()
    B = matrix(ZZ, L * A)
    n = abs(B.det())
    G = matrix(ZZ, B * diagonal_matrix(ZZ, [1, -k]) * B.transpose() / n)
    assert G.det() == -k
    f = select(n)
    M = matrix(ZZ, 3, 3)
    M[:2, :2] = G
    M[2, 2] = -f
    F = matrix(ZZ, list(abs(M.det()).factor()))
    v = vector(ZZ, pari.qfsolve([M, F]))
    assert v[2] and not v * M * v and gcd(v.list()) == 1
    w = B.transpose() * v[:2]
    h = (w[0] + K.gen() * w[1]) / L
    assert h.norm() * L**2 == f * n * v[2] ** 2
    return h


def support(group):
    P = set(base[1:])
    for g in group["items"] + cor[str(group["m"])]:
        for t in g["terms"]:
            x, y, u, v = map(ZZ, t)
            P.update(outside(u).prime_divisors())
            P.update(outside(gcd([x, y, v])).prime_divisors())
    assert P <= Pmax
    return P


@lru_cache(None)
def std(k):
    return tuple(normbs(k, base))


@lru_cache(None)
def add_extra(k, p):
    return extra_basis(k, p, choose_q(k)(p))


def getbasis(k, K, P, select):
    bs = [x + y * K.gen() for x, y, u, v in std(k)]
    for p in sorted(P.difference(base)):
        bs.append(K(p))
        if kronecker_symbol(k, p) > 0:
            x, y, _c, _z = extra_basis(k, p, select(p))
            bs.append(x + y * K.gen())
    return bs


def primitive(z):
    x, y = map(QQ, z)
    L = x.denominator().lcm(y.denominator())
    return ZZ(x * L), ZZ(y * L), L


def places(k, p):
    if not p:
        return [1, -1]
    if k % p == 0 or kronecker_symbol(k, p) < 0:
        return [0]
    h = ZZ(Mod(k, p).sqrt())
    return [h, -h]


def char(k, p, t, z):  # valuation and quadratic residue of unit
    x, y, L = z
    if not p:
        if t < 0:
            y = -y
        if x * y < 0:
            return int(x < 0) ^ int(x * x < k * y * y), 0
        return int(x < 0 or y < 0), 0
    il, L = L.val_unit(p)
    if t:
        mod = p
        v = ZZ(0)
        while not (x + y * t) % mod:
            t = (t - (t * t - k) * pow(2 * t, -1, mod * p)) % (mod * p)
            mod *= p
            v += 1
        u = ((x + y * t) // (mod // p)) * L
        r = kronecker_symbol(u, p)
        assert r
        return int((v - il) % 2), int(r < 0)
    if not k % p:
        vx = 2 * x.valuation(p)
        vy = 2 * y.valuation(p) + 1
        v = min(vx, vy)
        # Uniformizer pi=sqrt(k): p=pi^2/(k/p). The denominator
        # contributes (k/p)^il to the residue unit, even though its
        # contribution to the valuation is even. Work modulo squares.
        unit = (k // p) ** ((v // 2 + il) % 2)
        u = (x if vx < vy else y) // (p ** (v // 2)) * unit * L
        r = kronecker_symbol(u, p)
        assert r
        return int(v % 2), int(r < 0)
    v = min(x.valuation(p), y.valuation(p))
    r = kronecker_symbol((x * x - k * y * y) // (p ** (2 * v)), p)
    assert r
    return int((v - il) % 2), int(r < 0)


def hs(v, w, t):
    a, b = v
    c, unit = w
    return (a * (t * c + unit) + b * c) & 1
