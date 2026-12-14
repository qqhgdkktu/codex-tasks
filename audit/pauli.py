"""Alternative verification in a real Pauli basis.

This rebuilds the signs and the two primitive determinant polynomials from
scratch. The matrix-unit channel update and the main divided-difference code
are not used. Pass --full for the second 1,239-pair computation.
"""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
from math import comb, factorial, gcd
from pathlib import Path

from flint import fmpz_mat as Mat

if __package__:
    from .transition import LO, HI, U, V, W, require
else:
    from transition import LO, HI, U, V, W, require

EVIDENCE = Path(__file__).resolve().parents[1] / "evidence"


def weight(i):
    return ((i >> 3) | (i & 7)).bit_count()


def sign(i, j):
    return 1 - 2 * ((i & j).bit_count() % 2)


def overlap(i, x, y):
    return sum(sign(i & 7, j) * x[j ^ (i >> 3)] * y[j] for j in range(8))


def labels(bit):
    return [i for i in range(1, 64) if (i >> 3).bit_count() % 2 == bit]


def weights(t, bit, subtract=True):
    p, d = t.as_integer_ratio()
    power = [p**k * d ** (6 - k) for k in range(7)]
    data = []
    for i in labels(bit):
        row = []
        for j in labels(bit):
            ij = i ^ j
            left = sign(ij & 7, j >> 3)
            right = sign(j & 7, ij >> 3)
            value = (left + right) * power[weight(ij)]
            if subtract:
                value -= 2 * left * power[weight(i) + weight(j)]
            row.append((ij, value))
        data.append(row)
    return data


def evaluate(data, u):
    ex = [overlap(i, u, u) for i in range(64)]
    return Mat([[ex[i] * c for i, c in row] for row in data])


def inputs(q, u, v):
    t = 1 - 4 * q / 3
    p, d = t.as_integer_ratio()
    cost = evaluate(weights(t, 1, subtract=False), u)
    f = Mat([[overlap(i, u, v) * p ** weight(i) * d ** (3 - weight(i))] for i in labels(1)])
    return cost, f, d


def optimized_margin(q, u, v):
    cost, f, _ = inputs(q, u, v)
    value = (f.transpose() * cost.solve(f))[0, 0]
    return Q(int(value.p), int(value.q)) / sum(x * x for x in v) - Q(1, 2)


def fixed(q):
    cost, f, d = inputs(q, U, V)
    z = Mat([[sum(W[j][j ^ (i >> 3)] * sign(j, i & 7) for j in range(8))] for i in labels(1)])
    g = int((z.transpose() * f)[0, 0])
    h, rem = divmod(int((z.transpose() * cost * z)[0, 0]), 8 * d**3)
    require(not rem, "not integral")
    return g, h, 8 * d**3 * sum(x * x for x in V)


def grid(n):
    for i in range(n + 1):
        for j in range(n - i + 1):
            for k in range(n - i - j + 1):
                yield i, j, k


def samples():
    t = 1 - 4 * LO / 3
    forms = [weights(t, bit) for bit in (1, 0)]
    points = {}
    for i, j, k in grid(32):
        if i <= j <= k:
            u = (0, 1, i, 0, j, 0, 0, k)
            values = tuple(int(evaluate(form, u).det()) for form in forms)
            for key in set(permutations((i, j, k))):
                points[key] = values
    return points


def divide(num, den):
    value, r = divmod(num, den)
    require(not r, "nonintegral Newton coefficient")
    return value


def recover(raw, bit):
    n = 32 - bit
    # Inverse Vandermonde weights on the square grid.
    h = {ids: raw[ids][bit] for ids in grid(n)}
    for _ in range(3):
        h = {
            (a, b, k): divide(
                sum(
                    h[i, a, b] * (-1) ** (k - i) * (1 + int(i > 0)) * comb(2 * k, k - i)
                    for i in range(k + 1)
                ),
                factorial(2 * k),
            )
            for k, a, b in grid(n)
        }
    basis = [[1]]
    for k in range(n):
        old = basis[-1]
        basis.append([a - k * k * b for a, b in zip([0] + old, old + [0], strict=True)])
    for _ in range(3):
        h = {
            (a, b, k): sum(h[i, a, b] * basis[i][k] for i in range(k, n - a - b + 1))
            for k, a, b in grid(n)
        }
    content = gcd(*h.values())
    return {(n - sum(ids), *ids): c // content for ids, c in h.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    prior = optimized_margin(
        Q("0.22139222"), (0, 52, 52, 0, 52, 0, 0, 5), (-5, 0, 0, 72, 0, 72, 72, 0)
    )
    require(2576179 < 10**15 * prior < 2576180, "Goel, section 6.6")
    print("Goel pair: 2576179 < 10^15 (R - 1/2) < 2576180")
    for q in (LO, HI):
        g, h, b = fixed(q)
        require((2 * g * g > b * h if q == LO else 2 * g * g < b * h), "Pauli sign")
        require(optimized_margin(q, U, V) >= Q(g * g, b * h) - Q(1, 2), "optimization")
        if q == LO:
            target = (EVIDENCE / "transition.txt").read_text()
            for number in (g, h, b, 2 * g * g - b * h):
                require("= " + str(number) + "\n" in target, "different witness totals")
    print("Both fixed-observable signs and all four lower-endpoint totals agree.")
    if args.full:
        raw = samples()
        reference = (EVIDENCE / "parity.txt").read_text().splitlines()
        for bit, name in enumerate(("opposite", "same")):
            poly = recover(raw, bit)
            digest = sha256("".join(str(poly[k]) + "\n" for k in sorted(poly)).encode()).hexdigest()
            require(
                any(s.startswith(name + " ") and s.endswith(" " + digest) for s in reference),
                "different determinant",
            )
            print(name, len(poly), "matched", digest)


if __name__ == "__main__":
    main()
