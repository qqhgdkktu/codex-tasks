"""Parity ceiling for the three-use transition. Exact integers throughout.

Regenerate both determinant polynomials from the matrix entries. No samples,
stored roots or coefficient files are accepted as input. Run from the repository
root with Python 3.12 and python-flint 0.9.0.
"""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import permutations
from math import comb, gcd

from flint import fmpz_mat as Matrix, fmpz_poly as Poly

if __package__:
    from .transition import LO, I, image, require, scale, visibility
else:
    from transition import LO, I, image, require, scale, visibility

EVEN = (0, 3, 5, 6)
ODD = (1, 2, 4, 7)
M, N = 266541515377, 2500000000


def blocks(t, amps):
    """s K - 2 F F^T. First opposite parity, then equal parity modulo I."""
    a, b, c, d = amps
    u = (0, a, b, 0, c, 0, 0, d)
    rho = image(u, u, t)
    columns = [image([int(i == j) for j in I], u, t) for i in I]
    for labels, parities in ((EVEN, ODD), (ODD, EVEN)):
        pairs = [(i, j) for i in I for j in I if (i ^ j) in parities]
        if labels == ODD:
            pairs.remove((0, 0))
        K = Matrix(
            [
                [(rho[i][k] if j == l else 0) + (rho[j][l] if i == k else 0) for k, l in pairs]
                for i, j in pairs
            ]
        )
        F = Matrix([[columns[h][i][j] for h in labels] for i, j in pairs])
        yield K * scale(t) - 2 * F * F.transpose()


def determinants(t, amps):
    return tuple(mat.det() for mat in blocks(t, amps))


def check_anchor(t):
    for mat, size in zip(blocks(t, (1, 0, 0, 0)), (32, 31), strict=True):
        require(mat.nrows() == size and mat == mat.transpose(), "anchor shape")
        for r in range(1, size + 1):
            minor = Matrix([[mat[i, j] for j in range(r)] for i in range(r)])
            require(minor.det() > 0, ("leading minor", size, r))


def simplex(n):
    for i in range(n + 1):
        for j in range(n - i + 1):
            for k in range(n - i - j + 1):
                yield i, j, k


def grid(t):
    values = {}
    count = 0
    for i, j, k in simplex(32):
        if i >= j >= k:
            value = determinants(t, (1, i, j, k))
            count += 1
            for key in set(permutations((i, j, k))):
                values[key] = value
    require(len(values) == comb(35, 3), "incomplete lower set")
    print("Grid:", len(values), "triples,", count, "determinant pairs by symmetry")
    return values


def convert(row, newton):
    """Divided differences on 0, 1, 4, ... or Newton-to-monomial conversion."""
    if newton:
        for step in range(1, len(row)):
            for j in range(len(row) - 1, step - 1, -1):
                q, r = divmod(row[j] - row[j - 1], j * j - (j - step) ** 2)
                require(not r, "non-integral divided difference")
                row[j] = q
        return row
    poly = Poly([row[-1]])
    for j in range(len(row) - 2, -1, -1):
        poly = poly * Poly([-j * j, 1]) + row[j]
    return [poly[j] for j in range(len(row))]


def interpolate(values, block):
    degree = 32 - block
    h = {ijk: value[block] for ijk, value in values.items() if sum(ijk) <= degree}
    # Compute ALL mixed divided differences before converting ANY axis.
    for newton in (True, False):
        for axis in range(3):
            for j in range(degree + 1):
                for k in range(degree - j + 1):
                    line = []
                    for i in range(degree - j - k + 1):
                        key = [j, k]
                        key.insert(axis, i)
                        line.append(tuple(key))
                    row = convert([h[idx] for idx in line], newton)
                    h.update(zip(line, row, strict=True))
    content = 0
    for value in h.values():
        content = gcd(content, value)
    require(content > 0, "zero determinant")
    coeff = {(degree - sum(idx), *idx): int(value) // content for idx, value in h.items()}
    for key, value in coeff.items():
        require(coeff[tuple(sorted(key))] == value, ("symmetry", key))
    return coeff, content


def evaluate(coeff, amps):
    a, b, c, d = (x * x for x in amps)
    return sum(val * a**i * b**j * c**k * d**l for (i, j, k, l), val in coeff.items())


def shear(coeff, i, j, k=1, l=1):
    """Substitute variable i by k times i plus l times j."""
    result = defaultdict(int)
    for idx, val in coeff.items():
        e = idx[i]
        for r in range(e + 1):
            key = list(idx)
            key[i] = r
            key[j] += e - r
            result[tuple(key)] += val * comb(e, r) * k**r * l ** (e - r)
    return dict(result)


def signs(poly, degree, count, label):
    require(len(poly) == comb(degree + 3, 3), ("missing monomials", label))
    require(all(sum(key) == degree and min(key) >= 0 for key in poly), "degree")
    require(all(poly.values()), ("zero coefficient", label))
    negative = {key for key, val in poly.items() if val < 0}
    require(len(negative) == count, ("unexpected signs", label, len(negative)))
    digest = sha256("".join(str(poly[k]) + "\n" for k in sorted(poly)).encode()).hexdigest()
    print(label, "terms", len(poly), "negative", count, "sha256", digest)
    return negative


def coarse_signs(opposite, same):
    signs(same, 31, 0, "same")
    signs(opposite, 32, 220, "opposite")
    ordered = opposite
    for i in range(3):
        ordered = shear(ordered, i, i + 1)
    signs(ordered, 32, 5, "ordered")
    # c >= (M/N) d and c <= (M/N) d, respectively.
    left = shear({k: val * N ** k[3] for k, val in ordered.items()}, 2, 3, N, M)
    right = shear({k: val * M ** k[2] for k, val in ordered.items()}, 3, 2, M, N)
    signs(left, 32, 0, "large-c")
    bad = signs(right, 32, 2, "small-c")
    require(bad == {(1, 0, 30, 1), (0, 1, 30, 1)}, "unexpected negative terms")
    S = right[0, 0, 30, 2]
    for i, j in ((1, 0), (0, 1)):
        X, A = right[i, j, 30, 1], right[2 * i, 2 * j, 30, 0]
        require(A > 0 and S > 0 and X**2 < 2 * A * S, "completion of squares")
    print("Two positive quadratic forms. All four pure powers are untouched.")


R_MINUS = Fraction("106.61660615079")
R_PLUS = Fraction("106.61660615082")
EPSILON = Fraction("0.00000000012")


def shift(poly, i, j, ratio):
    """Replace i by i + ratio*j, multiplying the whole result by den(ratio)^32."""
    m, n = ratio.as_integer_ratio()
    return shear({key: v * n ** (32 - key[i]) for key, v in poly.items()}, i, j, n, m)


def exterior_signs(opposite, same):
    signs(same, 31, 0, "same")
    signs(opposite, 32, 220, "opposite")
    ordered = opposite
    for i in range(3):
        ordered = shear(ordered, i, i + 1)
    signs(ordered, 32, 5, "ordered")
    signs(shift(ordered, 2, 3, R_PLUS), 32, 0, "large-c")
    low = shift(ordered, 3, 2, 1 / R_MINUS)
    bad = signs(low, 32, 4, "small-c")
    require(
        bad == {(i, 1 - i, 31 - k, k) for i in (0, 1) for k in (0, 1)}, "unexpected negative terms"
    )
    for i, j, l, k in bad:
        X = low[i, j, l, k]
        A, S = low[2 * i, 2 * j, 30, 0], low[0, 0, 32 - 2 * k, 2 * k]
        require(A > 0 and S > 0 and X**2 < A * S, "four square completions")
    print("Four positive quadratic forms with the common factor C^30.")
    middle = shift(ordered, 2, 3, R_MINUS)
    for i in (0, 1):
        signs(shift(middle, i, 3, EPSILON), 32, 0, ("large-a", "large-b")[i])


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--coarse",
        action="store_true",
        help="standalone integer-only upper certificate at 0.221392221577124581",
    )
    args = parser.parse_args()
    q = Fraction("0.221392221577124581") if args.coarse else LO
    t = visibility(q)
    print("q =", q, " t =", t)
    check_anchor(t)
    print("Anchor: 32 + 31 positive leading minors")
    values = grid(t)
    polys = [interpolate(values, i) for i in range(2)]
    for amps in ((0, 1, -3, 4), (7, -11, 0, -2), (19, 13, 17, -23), (2, 2, 2, 2)):
        for (coeff, factor), value in zip(polys, determinants(t, amps), strict=True):
            require(evaluate(coeff, amps) * factor == value, ("off-grid test", amps))
    print("Both polynomial evaluations agree at four additional inputs.")
    verify = coarse_signs if args.coarse else exterior_signs
    verify(polys[0][0], polys[1][0])


if __name__ == "__main__":
    main()
