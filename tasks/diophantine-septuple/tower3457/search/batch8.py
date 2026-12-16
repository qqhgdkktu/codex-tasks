"""Combine two norms over K into the norm solution in degree 8."""


def compose(a, b, x, y, p, q, t, X, Y, Z, W):
    # N(X+Y√b)N(Z+W√(ab))=2t(x+p)
    # w=(u+t(p+q√b))(X-Y√b)(Z-W√(ab))/[2t(x+p)]
    d = 2 * (x + p)
    A = (x + p) * X - b * q * Y
    B = y * X
    C = q * X - (x + p) * Y
    D = -y * Y
    A, B, C, D = (
        (A * Z - a * b * D * W) / d,
        (B * Z - b * C * W) / d,
        (C * Z - a * B * W) / d,
        (D * Z - A * W) / d,
    )
    assert A * A + a * B * B - b * (C * C + a * D * D) == t * x
    assert 2 * (A * B - b * C * D) == t * y
    return A, B, C, D
