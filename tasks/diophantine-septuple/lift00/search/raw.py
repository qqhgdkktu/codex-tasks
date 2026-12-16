from common import K, L, k, rho, tgt
from sage.all import QQ, ZZ, gcd, pari

nf = K.pari_nf()
unit = pari.matrix(2, 2, [1, 0, 0, 1])
assert K.ideal(1).basis()[1] == rho and k % 4 == 3


def raw(m, n, f):
    return pari.matrix(2, 2, [m * n, m * (f % n), 0, m])


def gen(z):
    if not z:
        return nf.idealhnf(0)
    X, Y, H = tgt.primitive(z)
    if not Y:
        return raw(QQ(abs(X)) / H, ZZ(1), 0)
    g = gcd(X, Y)
    x = X // g
    y = Y // g
    n = abs(x * x - k * y * y)
    f = (x * pow(y, -1, n)) % n if n > 1 else ZZ(0)
    return raw(QQ(g) / H, n, f)


def off(T):
    m = QQ(T[1, 1])
    n = ZZ(T[0, 0] / T[1, 1])
    f = ZZ(T[0, 1] / T[1, 1])
    return raw(QQ((L.strip(m.numerator()), L.strip(m.denominator()))), L.strip(n), f)


def square(T):
    m = QQ(T[1, 1])
    n = ZZ(T[0, 0] / T[1, 1])
    return m.is_square() and n.is_square()


def integral(K0, z):
    return off(gen(z * z.denominator() ** 2))


def patch(T, E):
    D = unit
    while True:
        A = nf.idealadd(T, E)
        if A == unit:
            return D, T
        T = nf.idealdiv(T, A)
        G = nf.idealadd(D, A)
        D = nf.idealmul(nf.idealdiv(D, G), nf.idealdiv(A, G))
        E = A


def shape2(T):
    return QQ(T[0, 0] * T[1, 1]).height().nbits()


def cover(r, T, pairs):
    A = L.floorroot(K, K.ideal(r))
    D = unit
    patches = []
    for i, (R, S) in enumerate(pairs):
        if not R or not S:
            continue
        J = nf.idealadd(gen(R), nf.idealmul(gen(S), A.pari_hnf()))
        E = off(nf.idealdiv(gen(R * R - r * S * S), nf.idealmul(J, J)))
        assert QQ(E[1, 1]).denominator() == 1
        d, T = patch(T, E)
        if d != unit:
            D = nf.idealmul(D, d)
            patches.append((K.ideal(J), K.ideal(d), R, S))
        print("patch", i, shape2(d), shape2(T), flush=True)
        if square(T):
            break
    return A, K.ideal(D), T, patches


def solves(r, U, pairs):
    A, D, T, patches = cover(r, integral(K, U), pairs)
    assert square(T)
    J = L.floorroot(K, K.ideal(gen(U)) / D)
    Q, W, C = L.assemble(K, r, U, A, J, patches)
    return L.finish(r, U, Q, W, C)
