"""Eliminate z from the symmetric three-use stationary point.

The localization and existence of a critical point are separate hypotheses.
All arithmetic here is exact. Only python-flint and the standard library are used.
"""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from math import gcd

from flint import fmpz_mpoly_ctx, fmpz_poly, nmod_poly


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def sign(x, z):
    return (-1) ** ((x & z).bit_count())


def weight(p):
    return ((p >> 3) | (p & 7)).bit_count()


def orbit_determinant(t, z):
    """Sum Pauli basis vectors within each orbit under permutations of sites.

    P_{x,y}|j> = (-1)^(y.j) |j xor x>, p = 8*x + y.
    """
    u = [0, 1, 1, 0, 1, 0, 0, z]
    groups = defaultdict(list)
    for p in range(64):
        x, y = divmod(p, 8)
        if x.bit_count() % 2:
            key = (x.bit_count(), y.bit_count(), (x & y).bit_count())
            groups[key].append(p)
    orbits = list(groups.values())
    require(len(orbits) == 10, "orbit count")

    def moment(p):
        x, y = divmod(p, 8)
        return sum(sign(y, j) * u[j] * u[j ^ x] for j in range(8))

    ev = [moment(p) for p in range(64)]

    def entry(p, q):
        k = p ^ q
        left = sign(k & 7, q >> 3)
        right = sign(q & 7, k >> 3)
        return ev[k] * ((left + right) * t ** weight(k) - 2 * left * t ** (weight(p) + weight(q)))

    A = [[sum(entry(p, q) for p in a for q in b) for b in orbits] for a in orbits]
    require(all(A[i][j] == A[j][i] for i in range(10) for j in range(10)), "matrix symmetry")

    @lru_cache(None)
    def det(cols):
        if not cols:
            return 1
        i = len(cols) - 1
        return sum(
            (-1) ** (i + j) * A[i][c] * det(cols[:j] + cols[j + 1 :]) for j, c in enumerate(cols)
        )

    return det(tuple(range(10)))


def polynomial():
    ring = fmpz_mpoly_ctx.get(("s", "r"))
    s, r = ring.gens()
    # Temporary variable names s,r stand for t,z until the exponents are halved.
    det = orbit_determinant(s, r).to_dict()
    require(all(i % 2 == j % 2 == 0 for i, j in det), "odd exponent")
    squared = ring.from_dict({(i // 2, j // 2): c for (i, j), c in det.items()})
    prefactor = 26873856 * (s - 1) ** 6
    P = squared // prefactor
    require(P * prefactor == squared and P.degrees() == (10, 10), "determinant")
    print("P degrees", P.degrees(), "terms", len(P.to_dict()))
    D = P.discriminant(1)
    other = (
        2**204
        * 3**9
        * s**66
        * (s - 1) ** 12
        * (s + 1) ** 6
        * (2 * s - 1) ** 2
        * (3 * s + 1)
        * (232 * s**2 - 117 * s + 13) ** 2
    )
    H = D // other
    require(H * other == D and H.degrees() == (87, 0), "discriminant")
    coeff = [int(H.to_dict().get((i, 0), 0)) for i in range(88)]
    require(gcd(*coeff) == 1, "content")
    return coeff


def isolate(coeff):
    """Map the open interval in s=t^2 to the positive half-line."""
    d = 10**32
    n = 22139222157712458061741315580171
    low, high, den = (3 * d - 4 * (n + 1)) ** 2, (3 * d - 4 * n) ** 2, (3 * d) ** 2
    require(49 * den < 100 * low < 100 * high < 50 * den, "isolation interval")
    require(232 * 49**2 - 117 * 50 * 100 + 13 * 100**2 > 0, "quadratic factor")
    # (1+y)^87 den^87 H((low+high*y)/(den*(1+y))).
    num_poly = fmpz_poly([low, high])
    den_poly = fmpz_poly([den, den])
    transformed = fmpz_poly([coeff[-1]])
    power = fmpz_poly([1])
    for c in reversed(coeff[:-1]):
        power *= den_poly
        transformed = transformed * num_poly + c * power
    values = [int(v) for v in transformed.coeffs() if v]
    changes = sum(a * b < 0 for a, b in zip(values, values[1:]))
    require(transformed[0] * transformed[87] < 0 and changes == 1, "Descartes")
    print("One sign change and opposite endpoint signs on the squared interval.")


def irreducible(coeff):
    """Rabin's irreducibility test at the prime 47, with 87 = 3*29."""
    H = nmod_poly(coeff, 47)
    require(H.degree() == 87, "degree modulo 47")
    x = nmod_poly([0, 1], 47)
    y = x
    for i in range(1, 88):
        y = y.pow_mod(47, H)
        if i in (3, 29):
            require(H.gcd(y - x).degree() == 0, ("Frobenius gcd", i))
    require(y == x, "Frobenius power 87")
    norm = Fraction(-coeff[0], coeff[-1])
    require(norm < 0, "norm must exclude a square in the degree-87 field")
    print("Irreducible modulo 47. Norm of s =", norm)


def main():
    coeff = polynomial()
    isolate(coeff)
    irreducible(coeff)
    print(
        "H, ascending integers with one newline per coefficient, SHA-256",
        sha256("".join(str(v) + "\n" for v in coeff).encode()).hexdigest(),
    )
    print("The isolated t and the corresponding q have degree 174.")


if __name__ == "__main__":
    main()
