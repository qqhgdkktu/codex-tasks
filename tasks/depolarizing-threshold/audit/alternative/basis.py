"""Reconstruct the full chamber certificate using matrix units in the Y basis.

Run Python 3.10+ after building the adjacent triangular.cpp as triangular.
The checker and driver exchange native pairs of signed 64-bit integers.
The rational calculation starts at q_A. See the accompanying text for the
bound on variation across the enclosing interval of width 10**(-32).
"""

import subprocess
from array import array
from fractions import Fraction as F
from itertools import combinations_with_replacement, pairwise
from math import lcm
from pathlib import Path

qa = F("0.22139222157712458061741315580171")
t = 1 - 4 * qa / 3
p, d = t.as_integer_ratio()
sigma = (2 * d) ** 3
indices = list(range(8))
sign = [(-1) ** i.bit_count() for i in indices]
# Vertices scaled by six, ordered as in the receiving program.
V = [(6, 0, 0, 0), (6, 6, 0, 0), (6, 3, 3, 0), (6, 2, 2, 2)]


def m(vertex):
    # For U = [[1,-i],[1,i]] / sqrt(2), the odd vector x (amplitudes
    # vertex/6) transforms to i*m/(6*sqrt(8)). Its bitwise complement
    # transforms to sign*m/(6*sqrt(8)).
    return [
        sum(
            c * sign[b & i] * (1 if b != 7 else -1)
            for c, b in zip(vertex, (1, 2, 4, 7))
        )
        for i in indices
    ]


vec = list(map(m, V))


# sigma times the three-site channel applied to each matrix unit
def update(i, j):
    terms = {(i, j): 1}
    for b in (1, 2, 4):
        if (i ^ j) & b:
            terms = {key: 2 * p * v for key, v in terms.items()}
        else:
            terms = {
                (a ^ h, c ^ h): k * v
                for (a, c), v in terms.items()
                for (h, k) in [(0, d + p), (b, d - p)]
            }
    return terms


E = {(i, j): update(i, j) for i in indices for j in indices}


# Matrix of <W, T(rho) W + W T(rho)> - 2 tr(rho T(W)^* T(W)).
# Remove W_00 and record the lower triangle.
def cell(i, j):
    """Integer coefficients of rho[k,l] for a pair of matrix units.

    The first two terms represent the Sylvester map, using self-adjointness.
    The last contracts two channel outputs over their common row.
    """
    a, b = divmod(i, 8)
    c, e = divmod(j, 8)
    terms = {}

    def add(kl, n):
        terms[kl] = terms.get(kl, 0) + n

    if b == e:
        for kl, n in E[a, c].items():
            add(kl, sigma * n)
    if a == c:
        for kl, n in E[e, b].items():
            add(kl, sigma * n)
    for (r, k), u in E[a, b].items():
        for (s, col), v in E[c, e].items():
            if r == s:
                add((col, k), -2 * u * v)
    return terms


def anti(i):
    return i.bit_count() % 2


cells = [(anti(i), anti(j), cell(i, j)) for i in range(1, 64) for j in range(1, i + 1)]
den = 576 * sigma**2  # polarized density factor 1/(2*8*6*6)


def tensors():
    """Polarize the transformed density matrix at each pair of vertices.

    Equal parity gives a multiplier 1 + sign[i]*n_Y. Opposite parity
    gives n_Z - i*sign[i]*n_X. The factor i is omitted from cx here.
    """
    result = []
    for x, y in combinations_with_replacement(vec, 2):
        for a, b, terms in cells:
            c0 = cy = cx = cz = 0
            for (i, j), n in terms.items():
                k = n * (x[i] * y[j] + x[j] * y[i])
                if sign[i] == sign[j]:
                    if a != b:
                        raise ArithmeticError("unexpected mixed parity")
                    c0 += k
                    cy += k * sign[i]
                else:
                    if a == b:
                        raise ArithmeticError("unexpected equal parity")
                    cz += k
                    cx -= k * sign[i]
            result.append((a, b, c0, cy, cz, cx))
    return result


def tangents(nodes):
    for a, b in pairwise([F(n, 100) for n in nodes]):
        yield ((1 - a * b) / (1 + a * b), (a + b) / (1 + a * b))


radii = [None] + list(tangents([10, 14, 19, 25, 32, 40, 49, 59, 70, 82, 94, 100]))
angles = list(tangents([0, 5, 10, 15, 20, 25, 31, 37, 43, 50, 57, 65, 73, 82, 91, 100]))


def stream():
    """Send all ten polarizations at each of the 180 tangent nodes.

    Every element is rounded down once at scale 2**48 after evaluation
    at the rational endpoint. Each component error is less than 2**(-48).
    """
    values = tensors()
    for r in radii:
        for c, s in angles:
            if r is None:
                # cap coefficients for P+R^2 P', Q and 2R G
                coeffs = (F(101, 100), F(99, 100), F(1), F(1), s / 5, c / 5)
            else:
                y, h = r
                coeffs = (F(1), y, F(1), y, h * s, h * c)
            D = lcm(*(q.denominator for q in coeffs))
            a0, ay, b0, by, z, mx = map(lambda t: int(D * t), coeffs)
            unit = D * den
            rec = array("q")
            for a, b, c0, cy, cz, cx in values:
                if a == b:
                    value = a0 * c0 + ay * cy if a else b0 * c0 + by * cy
                    rec.append((value << 48) // unit)
                    rec.append(0)
                else:
                    rec.append(((z * cz) << 48) // unit)
                    rec.append(((mx * cx) << 48) // unit)
            if len(rec) != 40320 or rec.itemsize != 8:
                raise ArithmeticError("record size")
            yield rec


def main():
    executable = Path(__file__).resolve().with_name("triangular")
    if not executable.is_file():
        raise SystemExit("Build triangular.cpp as triangular next to basis.py first.")
    with subprocess.Popen([str(executable)], stdin=subprocess.PIPE) as runner:
        try:
            with runner.stdin as pipe:
                for record in stream():
                    pipe.write(record.tobytes())
        except BrokenPipeError:
            raise SystemExit(
                "The checker closed the stream before completion."
            ) from None
        if runner.wait() != 0:
            raise SystemExit("The matrix-unit certificate failed.")


if __name__ == "__main__":
    main()
