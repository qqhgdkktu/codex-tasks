"""Interval verification of the local three-use Schur complement.

Together with parity.py this isolates the parity threshold as the unique
double-root pair in a rational box. The checks use Arb with outward rounding.
"""

from fractions import Fraction as F

from flint import arb, arb_mat as Mat, ctx

if __package__:
    from .transition import LO, HI, require
    from .parity import R_MINUS, R_PLUS, EPSILON
else:
    from transition import LO, HI, require
    from parity import R_MINUS, R_PLUS, EPSILON

# Real Pauli P_i = X^a Z^b for i = 8*a+b. Only odd weights of a occur.
ORDER = [i for i in range(64) if (i >> 3).bit_count() % 2]
# Make the first coordinate in the new basis the sum of the three single-X
# coefficients in the old one. Columns after the first span its kernel.
CHANGE = Mat([[int(i == j) - int(i == 8 and j in (16, 32)) for j in ORDER] for i in ORDER])
DIRECTIONS = ((0, 1, 0, 0, -1, 0, 0, 0), (0, 0, 1, 0, -1, 0, 0, 0), (0, 0, 0, 0, 0, 0, 0, 1))
RADIUS = F("2e-12")
CENTER = F("0.09639629766787")
PROBE = F("0.0963962976678705626686338")


def ball(value, radius=0):
    return arb(value.numerator) / value.denominator + arb(0, radius.numerator) / radius.denominator


def chart():
    # Divide all four odd amplitudes by the mean of the largest three.
    low, high = 1 + R_MINUS, 1 + R_PLUS + 2 * EPSILON
    require(high / low < (1 + RADIUS) ** 2 and low / high > (1 - RADIUS) ** 2, "first three")
    require(0 < CENTER - RADIUS and (CENTER - RADIUS) ** 2 < 1 / high, "last, lower")
    require(1 / low < (CENTER + RADIUS) ** 2 and abs(PROBE - CENTER) < RADIUS / 2, "last, upper")


def weight(i):
    return ((i >> 3) | (i & 7)).bit_count()


def sign(i, j):
    return 1 - 2 * ((i & j).bit_count() % 2)


def form(t, u, v, dq=False):
    """Bilinear extension of the quadratic form in u, or its q derivative."""
    ev = [sum(sign(p & 7, j) * u[j ^ (p >> 3)] * v[j] for j in range(8)) for p in range(64)]
    powers = (
        [0] + [-arb(4) / 3 * k * t ** (k - 1) for k in range(1, 7)]
        if dq
        else [t**k for k in range(7)]
    )

    def entry(i, j):
        p = i ^ j
        left = sign(p & 7, j >> 3)
        right = sign(j & 7, p >> 3)
        return ev[p] * (
            (left + right) * powers[weight(p)] - 2 * left * powers[weight(i) + weight(j)]
        )

    raw = Mat([[entry(i, j) for j in ORDER] for i in ORDER])
    return CHANGE.transpose() * raw * CHANGE


def tail(v):
    return Mat([[v[i, 0]] for i in range(1, 32)])


def positive(mat):
    for n in range(1, mat.nrows() + 1):
        m = Mat([[mat[i, j] for j in range(n)] for i in range(n)])
        require(m.det() > 0, ("leading minor", n))


def schur(q, x, y, z, full=False):
    """Value, z derivative and, on the full box, uniform curvature checks."""
    u = (0, x, y, 0, 3 - x - y, 0, 0, z)
    t = 1 - 4 * q / 3
    a = form(t, u, u)
    b = Mat([[a[i, j] for j in range(1, 32)] for i in range(1, 32)])
    positive(b)
    # Precondition before interval inversion. For each B, (CB)^(-1) C = B^(-1).
    c = b.mid().inv()
    inv = (c * b).inv() * c
    w = Mat([[1]] + (-inv * tail(a)).tolist())

    def quadratic(m):
        return (w.transpose() * m * w)[0, 0]

    value = quadratic(a)
    gradients = [form(t, u, v) + form(t, v, u) for v in DIRECTIONS]
    if full:
        hq = quadratic(form(t, u, u, dq=True))
        require(20 < hq < 21, "q derivative")
        cols = [tail(m * w) for m in gradients]

        def entry(i, j):
            v, r = DIRECTIONS[i], DIRECTIONS[j]
            term = quadratic(form(t, v, r) + form(t, r, v))
            correction = (cols[i].transpose() * inv * cols[j])[0, 0]
            return term - 2 * correction

        hessian = Mat(
            [[entry(i, j) - arb(3) / 100 * int(i == j) for j in range(3)] for i in range(3)]
        )
        positive(hessian)
        print("Full box: 31 positive leading minors of B, 20 < h_q < 21, Hessian > 0.03 I")
    return value, quadratic(gradients[2])


def verify():
    chart()
    print("Exterior complement maps inside the chart.")
    schur(
        ball((LO + HI) / 2, (HI - LO) / 2),
        ball(1, RADIUS),
        ball(1, RADIUS),
        ball(CENTER, RADIUS),
        full=True,
    )
    for q in (LO, HI):
        h, slope = schur(ball(q), arb(1), arb(1), ball(PROBE))
        require(abs(slope) * 10**26 < 1, "probe slope")
        if q == LO:
            require(-2 < h * 10**31 < -1, "negative probe value")
            print("Lower: -2e-31 < h < -1e-31")
        else:
            require(1 < h * 10**32 < 2, "positive probe value")
            print("Upper: 1e-32 < h < 2e-32")
    require(F(1, 10**52) / (2 * F("0.03")) < F(1, 10**32), "minimum at upper end")
    print("At both endpoints |h_z| < 1e-26 at the probe.")


if __name__ == "__main__":
    with ctx.workprec(224):
        verify()
