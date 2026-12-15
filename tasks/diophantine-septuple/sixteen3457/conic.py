"""Conics over real quadratic fields via transfer of a ternary form."""

from sage.all import (
    ZZ,
    QQ,
    GF,
    vector,
    matrix,
    prod,
    pari,
    identity_matrix,
    block_diagonal_matrix,
    gcd,
    lcm,
    kronecker_symbol,
    QuadraticField,
    PolynomialRing,
)
import json
from localpoints import d, e, alpha_at
from rational import row


def strip(x, P):
    s = ZZ(1)
    for p in P:
        if not x % p:
            n, x = x.val_unit(p)
            if n % 2:
                s *= p
    assert abs(x).is_square()
    return s * (1 if x > 0 else -1)


def block(c, k, P):
    # Im(c (X+Y√k)²), with a square correction and an integral basis eliminating primes of even valuation.
    a, b = c[0], c[1]
    h = lcm(a.denominator(), b.denominator())
    x, y = ZZ(a * h * h), ZZ(b * h * h)
    g = gcd(x, y)
    assert y and x and g
    x //= g
    y //= g
    gs = strip(g, P)
    u = QQ(h) / ZZ(g // gs).sqrt()
    n = x * x - k * y * y
    s = strip(n, P)
    z = ZZ(n // s).sqrt()
    t = ZZ(-x * pow(y, -1, z * z)) % (z * z) if z > 1 else ZZ(0)
    if 2 * t > z * z:
        t -= z * z
    B = matrix(QQ, [[1, QQ(t) / z], [0, 1 / QQ(z)]])
    T = matrix(ZZ, B.inverse() * matrix(ZZ, [[0, k], [1, 0]]) * B)
    Q = matrix(ZZ, B.transpose() * matrix(ZZ, [[y, x], [x, k * y]]) * B * gs)
    assert Q.det() == -s * gs * gs and (Q * T).is_symmetric()
    return Q, T, u * B


def zero_quad(A):
    if A.right_kernel().dimension():
        return A.right_kernel().basis()[0]
    F = A.base_ring()
    n = A.nrows()
    assert n >= 2
    for i in range(n):
        if not A[i, i]:
            return vector(F, [int(j == i) for j in range(n)])
    for h in range(1, 100):
        v = vector(F, [0, 1] + ([F(h - 1)] if n >= 3 else []) + [0] * max(n - 3, 0))
        c = v * A * v
        b = (A * v)[0]
        a = A[0, 0]
        disc = b * b - a * c
        if disc.is_square():
            v[0] = (-b + disc.sqrt()) / a
            assert not v * A * v
            return v
    raise AssertionError("anisotropic")


def enlarge(Q, T, p, k):
    F = GF(p)
    R = Q.change_ring(F).right_kernel().basis_matrix()
    assert R.nrows()
    inert = kronecker_symbol(k, p) < 0
    if not inert:
        a = F(k).sqrt()
        for u in [a, -a]:
            M = (
                Q.change_ring(F)
                .stack(T.change_ring(F) - identity_matrix(F, 6) * u)
                .right_kernel()
                .basis_matrix()
            )
            if M.nrows():
                B = matrix(ZZ, M)
                C = matrix(ZZ, B * Q * B.transpose() / p).change_ring(F)
                v = zero_quad(C) * M
                L = matrix(F, [v])
                break
        else:
            raise AssertionError
    else:
        # Project a rational radical onto the +root eigenspace. The trace
        # form there is proportional to the restriction of QT+root*Q.
        z = PolynomialRing(F, "z").gen()
        K = GF(p * p, "r", modulus=z * z - F(k))
        r = K.gen()
        V = (T.change_ring(F) * R.transpose()).transpose().change_ring(
            K
        ) + r * R.change_ring(K)
        idx = V.transpose().pivots()
        B = matrix(ZZ, [R[j] for j in idx])
        C = matrix(ZZ, B * Q * B.transpose() / p).change_ring(K)
        A = matrix(ZZ, B * Q * T * B.transpose() / p).change_ring(K)
        v = zero_quad(A + r * C) * matrix(K, [V[j] for j in idx])
        L = matrix(F, [[x.polynomial()[i] for x in v] for i in [0, 1]])
    E = L.row_space().basis_matrix()
    B = matrix(ZZ, E)
    assert not (B * Q * B.transpose()).change_ring(ZZ.quotient(p * p))
    assert not (B * Q * T * B.transpose()).change_ring(ZZ.quotient(p * p))
    U = identity_matrix(QQ, 6)
    for i, j in enumerate(E.pivots()):
        U.set_column(j, B[i] / p)
    q = matrix(ZZ, U.transpose() * Q * U)
    t = matrix(ZZ, U.inverse() * T * U)
    return q, t, U


def minimize(Q, T, C, k, P):
    orig = Q.det()
    for p in P:
        if p == 2 or k % p == 0:
            continue
        while Q.det() % p == 0:
            Q, T, U = enlarge(Q, T, p, k)
            C = C * U
    assert T * T == k * identity_matrix(ZZ, 6)
    assert (Q * T).is_symmetric()
    print(
        "det Q",
        orig.nbits(),
        Q.det().factor(),
        "entries",
        max(t.nbits() for t in Q.list()),
        flush=True,
    )
    return Q, T, C


def lagr(Q):
    n = Q.nrows()
    if not n:
        return matrix(ZZ, 0, 0)
    if n == 2:
        if not Q[0, 0]:
            return matrix(ZZ, [[1, 0]])
        v = vector(ZZ, [-Q[0, 1] + ZZ(-Q.det()).sqrt(), Q[0, 0]])
        assert not v * Q * v
        return matrix(ZZ, [v / gcd(v.list())])
    F = matrix(ZZ, list(abs(Q.det()).factor()))
    if F.nrows():
        a = pari.qfsolve([Q, F])
    else:
        a = pari.qfsolve(Q)
    x = vector(ZZ, a)
    x = vector(ZZ, x / gcd(x.list()))
    assert not x * Q * x
    # primitive basis of x^perp, with first vector x
    A = matrix(ZZ, [Q * x]).right_kernel().basis_matrix()
    y = vector(ZZ, A.solve_left(x))
    D, U, V = matrix(ZZ, [y]).smith_form()
    assert abs(D[0, 0]) == 1
    B = matrix(ZZ, V.inverse() * A)[1:]
    Z = B * Q * B.transpose()
    assert Z.det() == -Q.det() // gcd(list(Q * x)) ** 2
    out = matrix(ZZ, [x]).stack(lagr(Z) * B)
    assert not out * Q * out.transpose()
    return out


def conic(l, m, j, coord=0):
    data = json.load(open("midnorm.json"))
    P = list(map(ZZ, data["P"][1:] + sum(json.load(open("primes.json"))["inert"], [])))
    k = (d, e)[l]
    K = QuadraticField(k, "r")
    item = next(z for z in data["charts"] if z["m"] == m)["items"][j]
    a = alpha_at(l, K.gen())[coord] * row(m)[coord]
    b = ZZ(item["x"]) + ZZ(item["y"]) * K.gen()
    blocks = [block(c, k, P) for c in [a * b, -b, -a]]
    Q, T, C = [block_diagonal_matrix(list(z)) for z in zip(*blocks)]
    print("begin", l, m, j, coord, k, flush=True)
    Q, T, C = minimize(Q, T, C, k, P)
    L = lagr(Q)
    G = L * Q * T * L.transpose()
    print(
        "det G",
        G.det().nbits(),
        [z.nbits() for z in G.elementary_divisors()],
        "A",
        max(z.nbits() for z in G.list()),
        flush=True,
    )
    return G, C * L.transpose(), K, a, b, k


def solve_quadratic(l, m, j, coord=0):
    G, A, K, a, b, k = conic(l, m, j, coord)
    rho = K.gen()
    if not G.det():
        v = G.right_kernel().basis()[0]
    else:
        G = matrix(ZZ, G / gcd(G.list()))
        t = G.det()
        Z = block_diagonal_matrix([G, matrix(ZZ, [[k * t]])])
        nn = abs(Z.det())
        ff = []
        for p in list(k.prime_divisors()) + [ZZ(2)]:
            if not nn % p:
                h, nn = nn.val_unit(p)
                ff.append((p, h))
        assert nn.is_square()
        v = nn.sqrt()
        for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]:
            if not v % p:
                h, v = v.val_unit(ZZ(p))
                ff.append((ZZ(p), 2 * h))
        power = 2
        if v.is_square():
            power = 4
            v = v.sqrt()
        ff.extend((p, h * power) for p, h in v.factor())
        ff = sorted(ff)
        assert abs(Z.det()) == prod(q**n for q, n in ff)
        print("factors", ff, flush=True)
        s = pari.qfsolve([Z, matrix(ZZ, list(ff))])
        x = vector(ZZ, s[:3])
        if not s[3]:
            v = x
        else:
            assert x * G * x == -k * t * ZZ(s[3]) ** 2
            B = matrix(ZZ, [G * x]).right_kernel().basis_matrix()
            M = B * G * B.transpose()
            if not M[0, 0]:
                v = B[0]
            else:
                r = QQ(-M.det() / k).sqrt() * rho
                v = (-M[0, 1] + r) * B[0] + M[0, 0] * B[1]
    assert not v * G * v
    z = A * v
    W = [z[i] + rho * z[i + 1] for i in [0, 2, 4]]
    u, v, w = W
    assert a * b * u * u - b * v * v - a * w * w == 0
    assert w
    x = b * u / w
    y = b * v / (w * a)
    # ab u²-b v² = a w² gives (bu/w)² - a (bv/aw)² = b
    assert x * x - a * y * y == b
    return x, y
