"""Solving quadratic norms by gluing a locally integral lattice before transfer."""

import operator
from functools import lru_cache, reduce

import targets as inputs
from conic import lagr, minimize
from sage.all import (
    QQ,
    ZZ,
    block_diagonal_matrix,
    gcd,
    identity_matrix,
    matrix,
    pari,
    prod,
    vector,
)


@lru_cache(None)
def primes():
    return sorted(
        set(
            map(
                ZZ, inputs.mid["P"][1:] + reduce(operator.iadd, inputs.raw["inert"], [])
            )
        )
    )


def strip(n):
    n = abs(ZZ(n))
    assert n
    return n.prime_to_m_part(primorial())


@lru_cache(None)
def primorial():
    return prod(primes())


@lru_cache(None)
def above(K, p):
    return K.primes_above(p)


def off(K, J, root=False):
    # J=m(n,f+sqrt(k)); drop S and take a square root when asked.
    u, v = J.basis()
    m = QQ(v[1])
    assert not u[1] and u[0] > 0 and m > 0
    n = ZZ(u[0] / m)
    f = ZZ(v[0] / m)
    assert (f * f - ZZ(K.gen() ** 2)) % n == 0
    m = QQ((strip(m.numerator()), strip(m.denominator())))
    n = strip(n)
    if root:
        assert n.is_square() and m.is_square(), (
            n.nbits(),
            m.numerator().nbits(),
            m.denominator().nbits(),
        )
        m = m.sqrt()
        n = n.sqrt()
    return K.ideal(m * n, m * ((f % n) + K.gen()))


def floorroot(K, J):
    # odd powers allowed in S
    H = off(K, J, True)
    R = J / (H * H)
    u, v = R.basis()
    n = abs(ZZ(u[0].numerator() * v[1].denominator()))
    assert strip(n) == 1
    for p in primes():
        if n % p:
            continue
        for P in above(K, p):
            j = R.valuation(P) // 2
            if j:
                H *= P**j
    return H


def hnf(cols):
    A = matrix(QQ, cols).transpose()
    h = A.denominator()
    T = matrix(ZZ, pari.mathnf(matrix(ZZ, h * A)))
    return T / h


def glued(K, r, U, R, S):
    # N(R+S sqrt(r)) is a square outside support; denominators are allowed.
    ZZ(K.gen() ** 2)
    A = floorroot(K, K.ideal(r))
    J = K.ideal(R) + K.ideal(S) * A
    D = off(K, K.ideal(R * R - r * S * S) / (J**2), True)
    assert D.is_integral()
    L = floorroot(K, K.ideal(U) / D)
    return assemble(K, r, U, A, L, [(J, D, R, S)])


def assemble(K, r, U, A, L, patches):
    k = ZZ(K.gen() ** 2)
    cols = [list(z) + [0, 0] for z in (~L).basis()] + [
        [0, 0] + list(z) for z in (~(L * A)).basis()
    ]
    for J, D, R, S in patches:
        M = (J * D * L) ** (-1)
        cols.extend(list(R * z) + list(S * z) for z in M.basis())
    C = hnf(cols)
    C = block_diagonal_matrix([C, hnf([list(z) for z in (~A).basis()])])
    q = block_diagonal_matrix(
        [matrix(QQ, [[z[1], z[0]], [z[0], k * z[1]]]) for z in (U, -r * U, r)]
    )
    w = block_diagonal_matrix([matrix(ZZ, [[0, k], [1, 0]])] * 3)
    # For k == 1 mod 4 the integral basis can be half-integral.
    # Clearing a common factor leaves the isotropic subspaces unchanged.
    gram = C.transpose() * q * C
    assert gram.denominator() in (1, 2)
    Q = matrix(ZZ, gram.denominator() * gram)
    T = matrix(ZZ, C.inverse() * w * C)
    assert T * T == k * identity_matrix(ZZ, 6)
    assert (Q * T).is_symmetric()
    assert strip(Q.det()) == 1
    return Q, T, C


def solve(r, U, R, S):
    K = r.parent()
    ZZ(K.gen() ** 2)
    K.gen()
    Q, T, C = glued(K, r, U, R, S)
    return finish(r, U, Q, T, C)


def finish(r, U, Q, T, C):
    K = r.parent()
    k = ZZ(K.gen() ** 2)
    rho = K.gen()
    Q, T, C = minimize(Q, T, C, k, primes())
    L = lagr(Q)
    G = L * Q * T * L.transpose()
    A = C * L.transpose()
    print("detG", G.det().nbits(), flush=True)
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
                slope = QQ(-M.det() / k).sqrt() * rho
                v = (-M[0, 1] + slope) * B[0] + M[0, 0] * B[1]
    assert not v * G * v
    z = A * v
    X, Y, Z = [z[j] + rho * z[j + 1] for j in (0, 2, 4)]
    assert U * (X * X - r * Y * Y) + r * Z * Z == 0 and Z
    x, y = U * Y / Z, U * X / (r * Z)
    assert x * x - r * y * y == U
    return x, y
