"""Exact and modular norm in the nine quadratic steps."""

from mq import Tower, add, sub, scale, mpz
from classes import load, D


def basis(j=0):
    y = [mpz(0)] * 32
    y[j] = mpz(1)
    return y


def vec(A):
    return [mpz(x) for x in A]


def constant(c):
    return scale(basis(), mpz(c))


def field(l, m, k, change=()):
    a, g, tw = load(l, m)
    assert k in (0, 16)
    T = Tower(D[l], a)
    if k:
        g = [scale(z, t) for z, t in zip(g, tw)]
    if change:
        for i, j in change:
            g[i] = T.mul(g[i], g[j])
    return T, g


def norm(T, G, H, C, mod=None, base=False):
    """Norm of H + sum C_j sqrt(G_j), with H,C_j in E."""

    def trim(x):
        return [v % mod for v in x] if mod else x

    def mul(x, y):
        return trim(T.mul(x, y))

    def sq(x):
        return trim(T.sq(x))

    def rad(c, g):
        if isinstance(c, list):
            return mul(sq(trim(c)), trim(g))
        return trim(scale(g, mpz(c) ** 2))

    H = trim(H)
    a, b, c, d = [rad(co, g) for co, g in zip(C, G)]
    h = sq(H)
    U = trim(sub(add(h, add(a, b)), add(c, d)))
    P = trim(add(sq(U), scale(sub(add(mul(h, add(a, b)), mul(a, b)), mul(c, d)), 4)))
    Q = mul(scale(H, 4), add(U, scale(b, 2)))
    R = mul(scale(H, 4), add(U, scale(a, 2)))
    J = scale(add(U, scale(h, 2)), 4)
    V = trim(sub(add(sq(P), mul(a, sq(Q))), mul(b, add(sq(R), mul(a, sq(J))))))
    W = scale(sub(mul(P, Q), mul(b, mul(R, J))), 2)
    y = trim(sub(sq(V), mul(a, sq(W))))
    while len(y) > (2 if base else 1):
        y = trim(T.norm(y))
    return y if base else y[0]


def tower_norm(T, G, H, C, mod=None):
    """Independent check by elimination of one outer radical per step."""
    t = Tower(T.d, T.rad[1:])
    a = H.copy() + [mpz(0)] * (512 - 32)
    for i, (g, c) in enumerate(zip(G, C)):
        t.rad.append(g)
        j = 32 << i
        a[j : j + 32] = c if isinstance(c, list) else constant(c)
    while len(a) > 1:
        a = t.norm(a)
        if mod:
            a = [z % mod for z in a]
    return a[0]
