"""Independent check of the thirteen tangent vectors at 83 by polynomial norms.

Run with SageMath's Python beside S3457.csv. No Jacobian arithmetic or input
from the Mumford-coordinate routines is used. The listed n are annihilators.
The exact orders are checked separately in sage_lie.py.

For the centered odd quintic v^2 = f(s), solve A+B*v = O(s^n) over F_83
on the v(0)=1 branch, with the pole bounds for L(n*infinity). Lift the
coefficients of A,B arbitrarily to Z/(83^2). The norm L = A^2 - f*B^2
is c*s^n modulo 83. For the degree n divisor of zeros all reducing to
(0,1), the monic abscissa polynomial changes from s^n to s^n + 83*H.
The first-order displacement of the negative Abel sum against w(s) ds
is [s^(n-1)] w(s) H(s). This follows by the first-order residue pairing
with H(s)/s^n, equivalently by the differential of the Abel map on
the symmetric power at n*(0,1). Take w = 1/v and s/v. The original
coordinate is s+q, giving the second component a shift by q times the
first. Both components use the same normalized ordinate.
"""
from pathlib import Path
import csv
from sage.all import GF, QQ, Zmod, PolynomialRing, PowerSeriesRing, matrix, prod

if not __debug__:
    raise RuntimeError("Enable assertions")

with Path(__file__).with_name("S3457.csv").open(newline="") as stream:
    row, = csv.reader(stream)
    assert row[0] == "S3457"
    T = tuple(map(QQ, row[1].split()))
assert len(T) == 6 and len(set(T)) == 6 and 0 not in T

p = 83
k = GF(p)
Z = Zmod(p**2)
S = PowerSeriesRing(k, "s", default_prec=1700)
R = PolynomialRing(Z, "x")
x = R.gen()

expected = [
    (834, (79, 12)), (278, (62, 62)),
    (264, (27, 54)), (264, (0, 11)),
    (524, (27, 66)), (524, (8, 41)),
    (152, (38, 25)), (76, (53, 70)),
    (252, (69, 45)), (84, (33, 75)),
    (746, (21, 33)), (746, (17, 57)),
    (788, (74, 73)),
]


def norm_vector(F, q, n):
    assert n >= 6 and n % 2 == 0
    assert all((1 + t*q).is_square() and k(1 + t*q) for t in F)
    coeffs = [t/(1 + q*t) for t in F]
    assert len({k(t) for t in coeffs} | {k(0)}) == 6
    f = prod(1 + Z(t)*x for t in coeffs)
    fbar = S([k(t) for t in f.list()])
    y = fbar.add_bigoh(n + 2).sqrt()
    if y[0] != 1:
        y = -y
    assert y[0] == 1

    # n=2d, deg(A)<=d, deg(B)<=d-3. Vanishing above degree d
    # determines B up to scale. A cancels the low coefficients.
    d = n//2
    W = matrix(k, [[y[i-j] for j in range(d-2)] for i in range(d+1, n)])
    basis = W.right_kernel().basis()
    assert len(basis) == 1
    b = S(list(basis[0]))
    a = -(b*y).truncate(d+1)
    assert a[0] == -b[0] and b[0]
    A = R([int(t) for t in a.list()])
    B = R([int(t) for t in b.list()])
    L = A**2 - f*B**2
    assert L.degree() == n
    c = k(L[n])
    assert c and all(k(L[i]) == 0 for i in range(n))

    # Modulo p the lower coefficients of the monic norm divided
    # by p are those of H. The leading coefficient plays no role.
    H = S([k(int(t)//p) for t in L.list()[:n]]) / c
    w = H/y
    return int(w[n-1]), int(w[n-2] + k(q)*w[n-1])


def main():
    models = [(T[:i] + T[i+1:], q) for i in range(6) for q in (QQ(0), T[i])]
    models.append((tuple(u - T[-1] for u in T[:-1]), QQ(0)))
    assert len(models) == len(expected) == 13
    vectors = []
    for i, ((F, q), (n, answer)) in enumerate(zip(models, expected), start=1):
        got = norm_vector(F, q, n)
        assert got == answer, (i, n, got, answer)
        vectors.append(got)
        print("norm vector", i, "annihilator", n, "coordinates", got)
    det = [int(matrix(k, vectors[j:j+2]).det()) for j in range(0, 12, 2)]
    assert det == [4, 48, 81, 7, 38, 55]
    assert matrix(k, [vectors[-1], (1, 0)]).det()
    print("Nonzero determinants at 83", det)


if __name__ == "__main__":
    main()

