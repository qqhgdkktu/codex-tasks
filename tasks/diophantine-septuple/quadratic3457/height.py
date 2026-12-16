"""Homogeneous Kummer ladders and first variations in two dimensions."""

import math

import kummer as k
from data import P0, P1, U, V
from kummer import pair, theta

p = 83
mod = p * p
J0 = theta(U)
J1 = theta(P1[0])
J2 = pair(P0, P1)
J3 = pair(P0, (P1[0], -P1[1]))
E0 = (1, 0)
a, b, c = 601, -4469256, 2857971600
assert (
    a == 2673 - 972 - 1100 and c == 53460**2 and b == 972 * 1100 - 2673 * (972 + 1100)
)


def bq(v, w):
    if len(v) == 4:
        return k.biq(v, w)
    z, x = v
    Z, X = w
    h = (
        (x * X + b * z * Z) * (x * Z + z * X)
        + 2 * a * x * X * z * Z
        + 2 * c * z * z * Z * Z
    )
    return [
        [(x * Z - z * X) ** 2, h],
        [h, (x * X - b * z * Z) ** 2 - 4 * c * z * Z * (x * Z + z * X + a * z * Z)],
    ]


def dup(v):
    if len(v) == 4:
        return k.dup(v)
    z, x = v
    return 4 * z * (x**3 + a * x * x * z + b * x * z * z + c * z**3), (
        x * x - b * z * z
    ) ** 2 - 4 * c * z * z * (2 * x * z + a * z * z)


def red(x, m=mod):
    return int(x.numerator) * pow(int(x.denominator), -1, m) % m


def mult(v, n, m=mod):
    v = tuple(red(x, m) for x in v)
    l = next(i for i, t in enumerate(v) if math.gcd(t, m) == 1)
    inv = pow(v[l], -1, m)
    d = len(v)
    C = {0: tuple([0] * (d - 1) + [1]), 1: v}

    def recur(j):
        if j in C:
            return C[j]
        r = j // 2
        if j % 2 == 0:
            w = tuple(t % m for t in dup(recur(r)))
        else:
            B = bq(recur(r + 1), recur(r))
            wl = B[l][l] * inv % m
            w = tuple((2 * B[l][i] - wl * v[i]) * inv % m for i in range(d))
            assert all(
                (2 * B[i][h] - w[i] * v[h] - v[i] * w[h]) % m == 0
                for i in range(d)
                for h in range(d)
            )
        assert math.gcd(*w, m) == 1
        C[j] = w
        return w

    return recur(n)


def jx(x):
    return theta(U + V * x)


def ex(x):
    return (1, 1485 * x)
