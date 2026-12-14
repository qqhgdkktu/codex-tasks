"""Exact three-use transition. Python integers and fractions, no linear solver."""

from fractions import Fraction as F

LO = F("0.22139222157712458061741315580171")
HI = F("0.22139222157712458061741315580172")
N = 10**20
U = (0, N, N, 0, N, 0, 0, 9639629766787056267)
V = (-6970330861598078667, 0, 0, N, 0, N, N, 0)
# The observable is Z = W^T. Index words from 000 to 111.
W = (
    (0, -2161264190416513214, -2161264190416513214, 0, -2161264190416513214, 0, 0, -152984424090422560),
    (9848256803990269848, 0, 0, -659383067471277588, 0, -659383067471277588, -1284563142508705450, 0),
    (9848256803990269848, 0, 0, -659383067471277588, 0, -1284563142508705450, -659383067471277588, 0),
    (0, 40592135614820624634, 40592135614820624634, 0, -6250132504505424813, 0, 0, 4151803711411078242),
    (9848256803990269848, 0, 0, -1284563142508705450, 0, -659383067471277588, -659383067471277588, 0),
    (0, 40592135614820624634, -6250132504505424813, 0, 40592135614820624634, 0, 0, 4151803711411078242),
    (0, -6250132504505424813, 40592135614820624634, 0, 40592135614820624634, 0, 0, 4151803711411078242),
    (-5464787312263889110, 0, 0, 41892278603551283602, 0, 41892278603551283602, 41892278603551283602, 0),
)
I = range(8)


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def visibility(q):
    require(isinstance(q, F) and 0 <= q <= F(3, 4), "use a rational Pauli probability")
    return 1 - 4*q/3


def scale(t):
    return (2*t.denominator)**3


def image(x, y, t):
    """Return s times the depolarizing image of the real outer product x y^T."""
    p, d = t.numerator, t.denominator
    m = [[xi*yj for yj in y] for xi in x]
    for h in (1, 2, 4):
        m = [[(2*p*m[i][j] if (i ^ j) & h else
               (d+p)*m[i][j] + (d-p)*m[i ^ h][j ^ h])
              for j in I] for i in I]
    return m


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def totals(q, u=U, v=V, w=W):
    require(len(u) == len(v) == len(w) == 8 and all(len(row) == 8 for row in w),
            "expected three qubits")
    require(dot(u, v) == 0 and min(dot(u, u), dot(v, v)) > 0, "orthogonal rays")
    t = visibility(q)
    b, c = image(u, u, t), image(v, u, t)
    g = sum(dot(w[i], c[i]) for i in I)
    h = sum(b[i][j] * sum(w[i][k]*w[j][k] + w[k][i]*w[k][j] for k in I)
            for i in I for j in I)
    require(h > 0, "positive denominator")
    return g, h, dot(v, v)*scale(t)


def margin(q, **kwargs):
    g, h, factor = totals(q, **kwargs)
    return F(g*g, h*factor) - F(1, 2)


def main():
    g, h, factor = totals(LO)
    print("q =", LO, " t =", visibility(LO), " s =", scale(visibility(LO)))
    print("G =", g)
    print("H =", h)
    print("s ||V||^2 =", factor)
    print("2G^2 - s ||V||^2 H =", 2*g*g - factor*h)
    require(HI - LO == F(1, 10**32), "bracket width")
    require(F(15532, 10**36) < margin(LO) < F(15533, 10**36), "lower sign")
    require(margin(HI) < 0, "upper sign for this matrix")
    print("1.5532e-32 < G^2/(s ||V||^2 H) - 1/2 < 1.5533e-32")
    print("At the upper endpoint the same matrix gives a negative margin.")


if __name__ == "__main__":
    main()
