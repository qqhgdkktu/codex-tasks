"""Numerical specializations of Flynn's Kummer forms. Indices start at zero."""

from data import HERE, Q, U, json, math
from data import W as rs


def coeffs(rs):
    c = [1]
    for r in rs:
        c = [u - r * v for u, v in zip([0] + c, c + [0])]
    return c + [0]


f = coeffs(rs)


def decode(d):
    return {tuple(map(int, k)): v for k, v in d.items()}


raw = json.loads((HERE / "forms.json").read_text())
delta = {i: decode(d) for i, d in enumerate(raw["delta"])}
B = {
    (i, j): decode(raw["B"][str(min(i, j)) + str(max(i, j))])
    for i in range(4)
    for j in range(4)
}
assert len(delta) == 4
assert all(sum(k) == 4 and len(k) == 4 for d in delta.values() for k in d)
assert all(sum(k[:4]) == sum(k[4:]) == 2 and len(k) == 8 for d in B.values() for k in d)
assert all(P == {k[4:] + k[:4]: v for k, v in P.items()} for P in B.values())


def evaluate(P, z):
    return sum(c * math.prod(t**a for t, a in zip(z, k) if a) for k, c in P.items())


def dup(x):
    return tuple(evaluate(delta[i], x) for i in range(4))


def biq(x, y):
    z = tuple(x) + tuple(y)
    return [[evaluate(B[i, j], z) for j in range(4)] for i in range(4)]


O = (0, 0, 0, 1)


def theta(x):
    return (0, 1, x, x * x)


def pair(A, C):
    x, y = A
    u, v = C
    s, t = x + u, x * u
    F0 = (
        2 * f[0] + f[1] * s + 2 * f[2] * t + f[3] * s * t + 2 * f[4] * t * t + s * t * t
    )
    return (1, s, t, Q(F0 - 2 * y * v, (x - u) ** 2))


def primitive(x):
    m = math.lcm(*(t.denominator for t in x))
    z = [int(t * m) for t in x]
    g = math.gcd(*z)
    return tuple(t // g for t in z)


if __name__ == "__main__":
    print("term counts", [len(p) for p in delta.values()], [len(p) for p in B.values()])
    assert dup(O) == O
    # The first and fourth duplication coordinates on the theta divisor.
    # The right-hand sides and the substituted quartics have degree at most 8.
    for t in range(9):
        F = sum(a * t**j for j, a in enumerate(f))
        G = sum(j * a * t ** (j - 1) for j, a in enumerate(f) if j)
        D = dup(theta(t))
        assert D[0] == 4 * F
        assert D[3] == G * G - 4 * F * (
            f[2] + 2 * f[3] * t + 4 * f[4] * t**2 + 6 * t**3
        )
    u = U
    d = dup(theta(u))
    assert d[0] == 4 * math.prod(u - r for r in rs) and d[:3] == (
        d[0],
        2 * u * d[0],
        u * u * d[0],
    )
    for A in [O, theta(u), d, dup(d)]:
        M = biq(A, A)
        assert tuple([2 * M[i][3] for i in range(3)] + [M[3][3]]) == dup(A)
        N = biq(A, O)
        assert all(N[i][j] == A[i] * A[j] for i in range(4) for j in range(4))
    print("B(A,A) recovers duplication, B(A,O)=AA^t.")
