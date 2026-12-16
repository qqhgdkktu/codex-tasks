"""Conics over K with arbitrary known congruences, without factoring the norms."""

from lattice import *


def patch(T, E):
    # Return parity-equivalent part on supp(E), with exponents <= those of E.
    K = T.number_field()
    D = K.ideal(1)
    while True:
        A = T + E
        if A.is_one():
            return D, T
        T = T / A
        G = D + A
        D = (D / G) * (A / G)
        E = A


def integral(K, U):
    return off(K, K.ideal(U * U.denominator() ** 2))


def cover(r, T, pairs):
    K = r.parent()
    A = floorroot(K, K.ideal(r))
    D = K.ideal(1)
    patches = []
    for R, S in pairs:
        if not R or not S:
            continue
        J = K.ideal(R) + K.ideal(S) * A
        E = off(K, K.ideal(R * R - r * S * S) / (J**2))
        assert E.is_integral()
        d, T = patch(T, E)
        if not d.is_one():
            D *= d
            patches.append((J, d, R, S))
    return A, D, T, patches


def solves(r, U, pairs):
    K = r.parent()
    A, D, T, patches = cover(r, integral(K, U), pairs)
    off(K, T, True)
    L = floorroot(K, K.ideal(U) / D)
    Q, W, C = assemble(K, r, U, A, L, patches)
    return finish(r, U, Q, W, C)
