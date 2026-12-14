"""Computational-basis orbit determinant and a second discriminant calculation."""

from collections import defaultdict
from flint import fmpz_poly, fmpz_mpoly_ctx

if __package__:
    from .algebraic import orbit_determinant, polynomial, require
else:
    from algebraic import orbit_determinant, polynomial, require
from flint import fmpz_mat


def orbit_entries():
    out = defaultdict(list)
    for i in range(8):
        for j in range(8):
            if (i ^ j).bit_count() % 2 == 1:
                out[i.bit_count(), j.bit_count(), (i & j).bit_count()].append((i, j))
    return list(out.values())


def determinant_computational(t, z):
    # S=8 D^3. Compute each image by expanding exact common flipped bits.
    u = [0, 1, 1, 0, 1, 0, 0, z]

    def image(x):
        B = [[0 for _ in range(8)] for _ in range(8)]
        for i in range(8):
            for j in range(8):
                if not x[i] or not u[j]:
                    continue
                d = i ^ j
                for m in range(8):
                    if m & d:
                        continue
                    a = m.bit_count()
                    b = d.bit_count()
                    B[i ^ m][j ^ m] += (
                        x[i] * u[j] * (1 + t) ** (3 - b - a) * (1 - t) ** a * (2 * t) ** b
                    )
        return B

    B = image(u)
    groups = orbit_entries()
    E = [image([int(i == j) for j in range(8)]) for i in (0, 3, 5, 6)]
    G = [[sum(U[i][j] for i, j in row) for U in E] for row in groups]

    def val(i, j):
        k = 0
        for a, b in groups[i]:
            for c, d in groups[j]:
                if a == c:
                    k += B[b][d]
                if b == d:
                    k += B[a][c]
        return 8 * k - 2 * sum(X * Y for X, Y in zip(G[i], G[j]))

    A = [[val(i, j) for i in range(10)] for j in range(10)]
    # Fraction-free Bareiss algorithm.
    scale = 1
    for i in range(9):
        pivot = A[i][i]
        for j in range(i + 1, 10):
            for k in range(i + 1, 10):
                h = pivot * A[j][k] - A[j][i] * A[i][k]
                A[j][k] = h // scale
                require(A[j][k] * scale == h, "Bareiss division")
        scale = pivot
    return A[9][9]


def check():
    ctx = fmpz_mpoly_ctx.get(("s", "r"))
    t, z = ctx.gens()
    exact = determinant_computational(t, z)
    witness = orbit_determinant(t, z)
    require(exact == witness * 8**10, "different orbit determinant")
    print("Independent direct computational orbits and Bareiss determinant agree exactly.")
    P = ctx.from_dict({(i // 2, j // 2): a for (i, j), a in witness.to_dict().items()}) // (
        26873856 * (t - 1) ** 6
    )
    H = fmpz_poly(polynomial())
    lead = sum(a * t**i for (i, j), a in P.to_dict().items() if j == 10)
    require(
        lead == (2 * t - 1) * (3 * t + 1) * (8 * t**3 - 3 * t - 1) * (t - 1) ** 2,
        "leading coefficient",
    )
    print("Leading coefficient in r verified.")
    for s in range(2, 183):
        pol = [sum(a * s**i for (i, j), a in P.to_dict().items() if j == k) for k in range(11)]
        dpol = [i * pol[i] for i in range(1, 11)]
        A = [[0] * i + pol[::-1] + [0] * (8 - i) for i in range(9)]
        A += [[0] * i + dpol[::-1] + [0] * (9 - i) for i in range(10)]
        resultant = fmpz_mat(A).det()
        factor = (
            2**204
            * 3**9
            * s**66
            * (s - 1) ** 12
            * (s + 1) ** 6
            * (2 * s - 1) ** 2
            * (3 * s + 1)
            * (232 * s * s - 117 * s + 13) ** 2
        )
        require(resultant == -pol[-1] * factor * H(s), ("resultant", s))
    print("Discriminant verified by integer Sylvester determinants at 181 points for degree <=180.")


if __name__ == "__main__":
    check()
