"""Interval verification of constrained minimum using elementary matrices.
Independent of the Pauli basis and parity witness scripts.
"""

from flint import arb as R, arb_mat as Mat, ctx
from fractions import Fraction as Q


def require(value):
    if not value:
        raise ArithmeticError("independent interval check failed")


a = "0.22139222157712458061741315580171"
b = "0.22139222157712458061741315580172"
z0 = "0.0963962976678705626686338"
zc = "0.09639629766787"
amp = [1, 2, 4, 7]
even = [0, 3, 5, 6]
I = range(8)
off = [(i, j) for i in I for j in I if (i ^ j).bit_count() % 2 == 1]
require(off[0] == (0, 1))
sel = [(i ^ j).bit_count() == 1 for i, j in off]
# For any W=Z^T, sum of 3 single-X coefficients of Z is sum_{|i xor j|=1} W_ij / 8.
# Contrast basis on 24 selected entries, 8 free unselected entries.
selected = [i for i in range(32) if sel[i]]
other = [i for i in range(32) if not sel[i]]


def row(i):
    if i in other:
        return [0] * 24 + [int(j == i) for j in other]
    r = selected.index(i)
    return [R(1) / 3] + [int(r < j) - j * int(r == j) for j in range(1, 24)] + [0] * 8


with ctx.workprec(256):
    T = Mat([row(i) for i in range(32)])


def tables(q):
    t = 1 - 4 * q / 3
    a, b = (1 + t) / 2, (1 - t) / 2
    table = {}
    for i in I:
        for j in I:
            delta = i ^ j
            d = delta.bit_count()
            terms = []
            for h in I:
                if h & delta:
                    continue
                r = h.bit_count()
                k = 3 - d - r
                p = a**k * b**r * t**d
                dp = p * ((2 * R(r) / b) - (2 * R(k) / a) - (4 * R(d) / t)) / 3
                terms.append((i ^ h, j ^ h, p, dp))
            table[i, j] = terms
    return table


def raw(table, u, v, diff):
    A = Mat(8, 8)
    Fi = Mat(32, 4)
    Fj = Mat(32, 4)
    for i, x in zip(amp, u):
        for j, y in zip(amp, v):
            for l, r, p, dp in table[i, j]:
                A[l, r] += x * y * (dp if diff else p)

    def ff(F, u, dif):
        for ii, i in enumerate(even):
            for j, x in zip(amp, u):
                for l, r, p, dp in table[i, j]:
                    F[off.index((l, r)), ii] += x * (dp if dif else p)

    ff(Fi, u, diff)
    ff(Fj, v, False)
    M = Mat(
        [[(A[i, k] if j == l else 0) + (A[j, l] if i == k else 0) for k, l in off] for i, j in off]
    )
    Z = Fi * Fj.transpose()
    if diff:
        Z = Z + Z.transpose()
    out = M - 2 * Z
    return T.transpose() * out * T


def bottom(M):
    return Mat([[M[i, j] for j in range(1, M.ncols())] for i in range(1, M.nrows())])


def lower(M):
    return Mat([[M[i, 0]] for i in range(1, M.nrows())])


def sylvester(B):
    minors = []
    for n in range(1, B.nrows() + 1):
        m = Mat([[B[i, j] for i in range(n)] for j in range(n)]).det()
        if not m > 0:
            raise ArithmeticError((n, m))
        minors.append(m)
    return minors


def evaluate(q, x, y, z):
    table = tables(q)
    v = (x, y, 3 - x - y, z)
    E = ((1, 0, -1, 0), (0, 1, -1, 0), (0, 0, 0, 1))
    A = raw(table, v, v, False)
    B = bottom(A)
    minors = sylvester(B)
    col = lower(A)
    # Right preconditioning here instead of left multiplication.
    C = B.mid().inv()
    ii = C * (B * C).inv()
    w = Mat([[1]] + (-ii * col).tolist())

    def quad(M):
        return (w.transpose() * M * w)[0, 0]

    def bil(u, v):
        Z = raw(table, u, v, False)
        return Z + Z.transpose()

    h = quad(A)
    hq = quad(raw(table, v, v, True))
    D = [bil(v, e) for e in E]
    L = [lower(M * w) for M in D]
    grad = [quad(M) for M in D]
    Hess = Mat(
        [
            [quad(bil(E[i], E[j])) - 2 * (L[i].transpose() * ii * L[j])[0, 0] for i in range(3)]
            for j in range(3)
        ]
    )
    Hshift = Hess - R("0.03") * Mat([[int(i == j) for i in range(3)] for j in range(3)])
    m = sylvester(Hshift)
    print("B has 31 positive leading minors.")
    print("h", h.str(15), "h_q", hq.str(12))
    print("grad", [g.str(9) for g in grad])
    print("Hessian", [[Hess[i, j].str(8) for j in range(3)] for i in range(3)])
    print("Lower bounds on leading minors of Hessian - 0.03 I:", [v.lower().str(12) for v in m])
    require(hq > 20 and m[0] > R("0.3") and m[1] > R("0.06") and m[2] > R("0.0001"))

    return h, grad[2]


def geometry():
    p = Q("106.61660615082")
    m = Q("106.61660615079")
    E = Q("0.00000000012")
    A = 1 + m
    B = 1 + p + 2 * E
    delta = Q("2e-12")
    require(B / A < (1 + delta) ** 2 and A / B > (1 - delta) ** 2)
    require((Q(zc) - delta) ** 2 * B < 1 < (Q(zc) + delta) ** 2 * A)
    require(Q(zc) - delta < Q(z0) < Q(zc) + delta)
    print("geometry passed")


if __name__ == "__main__":
    ctx.prec = 256
    geometry()
    ha, ga = evaluate(R(a), R(1), R(1), R(z0))
    hb, gb = evaluate(R(b), R(1), R(1), R(z0))
    require(ha < 0 and hb > gb**2 / (2 * R("0.03")))
    evaluate(
        R("0.22139222157712458 +/- 1e-18"), R("1 +/- 2e-12"), R("1 +/- 2e-12"), R(zc + " +/- 2e-12")
    )

    qc = R(a + " +/- 1.1e-32")
    interval, g = evaluate(qc, R(1), R(1), R(z0))
    require(abs(g) < R("1e-21"))
    print("passed uniform interior condition")
