"""Local lifts at 2 and at the two real places of each quadratic field."""

from sage.all import QQ, Qp, RealIntervalField, matrix, prod, vector

from functions import Cube, subset
from localpoints import (
    B,
    U,
    W,
    alpha_at,
    basispts,
    check,
    coords,
    d,
    dual,
    e,
    loadbridge,
    nrm,
    points,
    pt_at,
    ptadd,
    reps,
    shift,
    shiftpts,
    splitpoint,
    test,
    trans,
)


def conjug(x):
    w = x.parent().gen()
    q = x.polynomial()
    return q[0] + q[1] * (-2 - w)


def toF(t):
    z = t.polynomial()
    assert z[1] == 0, z[1]
    return z[0]


def half(H):
    """Interpolate one half of -R_A. The support and chosen roots are rational at 2."""
    b, c, u, v = H
    U0 = [u.parent()(toF(U(H, w)).sqrt()) for w in W]
    U0[-1] = nrm(H) / prod(U0[:4])
    K = u.parent()
    M = matrix(K, [[1, w, w * w, -p, -p * w] for w, p in zip(W, U0)])
    r = vector(K, [p * w * w - w**3 for w, p in zip(W, U0)])
    assert M.det()
    z = M.solve_right(r)
    # g(X) mod U
    k = z[1] + z[2] * b + b * b - c
    t = z[0] - z[2] * c - c * b
    assert k * v == u * t and k
    B = -z[4]
    C = z[3]
    J = B, C, -(z[1] + z[2] * B + B * B - C) * u / k, -(z[0] - z[2] * C - C * B) * u / k
    assert all(U(J, w) for w in W) and B * B != 4 * C
    assert nrm(J) and u and k and J[2] and all(conjug(x) == x for x in J[:2])
    check(J)
    return J


def dyadic(prec=320, extra=0):
    F = Qp(2, prec)
    K, r = dual(2, F, d)
    M, s = dual(2, F, e)
    c = pt_at(0, r)
    A = alpha_at(0, r)
    eta = [QQ(x[0]) + QQ(x[1]) * r for x in shift]
    C0 = half((c[0], c[1], -c[2], -c[3]))
    Y, beta = trans(C0, [K(1)] * 5, c, eta)
    assert Y == tuple(map(conjug, C0))
    mu = []
    for w, a, o in zip(W, A, beta):
        assert conjug(o) * o == 1
        q = 1 + 1 / o if o != -1 else r
        mu.append(toF(U(C0, w) / a / q**2))
    rep = basispts(F, 2, mu, reps(2, F))
    pts = shiftpts(2, F, rep)
    smooth = points(2, F, extra)
    a = next(smooth)
    b = next(smooth)
    cd = next(smooth)
    H = C0
    for x, y in [a, b, cd] + pts + [a, b, cd]:
        H = ptadd(H, K(x), K(y))
    Z = coords(H, A)
    test(H, Z, A)
    G, zs = trans(H, Z, c, eta)
    assert G == tuple(map(conjug, H)) and zs == list(map(conjug, Z))
    # Algebraically, these are roots of the same nonzero square.
    # Require enough relative precision to exclude the opposite sign.
    for a0, b0 in zip(zs, Z):
        assert min(a0.precision_relative(), b0.precision_relative()) > 10
        assert a0 != -conjug(b0)
    D0 = [M(1), M(d)]
    R = Cube(D0, {1: M(1)})

    def up(x):
        y = x.polynomial()
        return R * M(y[1]) + M(y[0] - y[1])

    H0 = tuple(map(up, H))
    Z0 = list(map(up, Z))

    def emb(z):
        return Cube(D0, M(z))

    def get(v):
        a, b, c, g = map(emb, map(QQ, v))
        return a + b * R + c * s + g * R * s

    D = -get(B["u"][1]), get(B["u"][0]), get(B["v"][1]), get(B["v"][0])
    E = list(map(get, B["scale"]))
    G, t0 = trans(H0, Z0, D, E)

    def down(x):
        assert x.v.get(1, 0) == 0
        return x.v[0]

    G = tuple(map(down, G))
    t0 = list(map(down, t0))
    test(G, t0, alpha_at(1, s))
    return [(0, r, H, Z), (1, s, G, t0)]


def sh(a, b):
    """Solve the primitive norm conic modulo the seventh power of a uniformizer."""
    K = a.parent()
    pi = K.uniformizer()
    aa = a.unit_part() * pi ** (a.valuation() % 2)
    bb = b.unit_part() * pi ** (b.valuation() % 2)

    def key(x):
        if x == 0 or x.valuation() >= 7:
            return 0
        return sum(int(x.expansion(j)) << j for j in range(7))

    powers = [pi**j for j in range(7)]
    V = [sum(subset(powers, i), K(0)) ** 2 for i in range(128)]
    terms = [[x * v for v in V] for x in [K(1), -aa, -bb]]
    for i in range(3):
        S0 = {key(x) for x in terms[(i + 2) % 3]}
        if any(key(-terms[i][1] - y) in S0 for y in terms[(i + 1) % 3]):
            return 1
    return -1


def realpoints(prec=4096, extra=0):
    F = RealIntervalField(prec)
    r, s = F(d).sqrt(), F(e).sqrt()
    A = alpha_at(0, r)
    Y, Z = splitpoint(0, F, A, extra)
    pts = [(0, r, Y, Z)]
    for b in [s, -s]:
        h, eta = loadbridge(r, b)
        H, T0 = trans(Y, Z, h, eta)
        test(H, T0, alpha_at(1, b))
        pts.append((1, b, H, T0))
        h, eta = loadbridge(-r, b, True)
        G, t0 = trans(H, T0, h, eta)
        test(G, t0, alpha_at(0, -r))
        if b > 0:
            pts.append((0, -r, G, t0))
        else:
            assert all(
                (x - y).contains_zero()
                for x, y in zip(list(G) + t0, list(pts[2][2]) + pts[2][3])
            )
    return pts
