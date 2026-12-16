"""Direct tangent evaluation by mixed translations rather than a local height slope.

All computations are at 83 modulo 83^2, so the p-adic logarithm is divided by p.
The numerical output tests the normalization. Its use for arbitrary p-adic depth
requires the separate linearization argument.
"""

from functools import lru_cache

from corrections import entries
from data import HERE, P0, P1, L, Q, U, V, json, math, red, val
from sieve import A, B, C, P, mul
from tangent import dadd, direction, m, p, scale


def fermat(x):
    u = red(x, m)
    assert u % p
    return ((pow(u, 1 - p, m) - 1) // p) % p


def mulv(x, n):
    r = tuple(t % m for t in x)
    return scale(n, r)


def translate(n):
    prev = tuple(t % m for t in entries["D0"])
    z = tuple(t % m for t in entries["D0+D1"])
    v = tuple(t % m for t in entries["D1"])
    for j in range(1, n):
        prev, z = z, dadd(z, v, prev)
    assert z[1] % p and all((x - z[1] * y) % p == 0 for x, y in zip(z, entries["D0"]))
    return z


@lru_cache(None)
def psi(n):
    # Division polynomials specialized at (X,Y)=(0,53460).
    if n == 0:
        return 0
    if n == 1:
        return 1
    if n == 2:
        return 2 * P[1] % m
    if n == 3:
        return (4 * A * C - B * B) % m
    if n == 4:
        return (2 * P[1] * (2 * B * (4 * A * C - B * B) - 16 * C * C)) % m
    j = n // 2
    if n % 2:
        return (psi(j + 2) * psi(j) ** 3 - psi(j - 1) * psi(j + 1) ** 3) % m
    return (
        psi(j)
        * pow(psi(2), -1, m)
        * (psi(j + 2) * psi(j - 1) ** 2 - psi(j - 2) * psi(j + 1) ** 2)
        % m
    )


def ell(n):
    return psi(n) ** 2 % m, -psi(n + 1) * psi(n - 1) % m


def direct():
    n = 746
    mu = json.loads((HERE / "mu.json").read_text())
    c = {
        key: sum(red(Q(v), p) * fermat(int(q)) for q, v in vals.items()) % p
        for key, vals in mu.items()
    }
    J0, J1 = entries["D0"], entries["D1"]
    c0, c1, cp, ce = (c[nm] for nm in ["D0", "D1", "D0+D1", "E"])
    mixed = translate(n)
    t0 = (
        fermat(mulv(J0, n + 1)[1]) - fermat(J0[1]) - fermat(mulv(J0, n)[3]) - 2 * n * c0
    ) % p
    t1 = (
        fermat(mixed[1]) - fermat(J0[1]) - fermat(mulv(J1, n)[3]) - n * (cp - c0 - c1)
    ) % p
    # Compute the coordinates in the monic model, without using old table entries.
    (a, b), _, _ = direction(P0, n)
    (u, v), _, _ = direction(P1, n)
    d = pow(a * v - b * u, -1, p)
    z = red(Q(V, L), p)
    r = (v - u * U) * z * d % p
    s = (a * U - b) * z * d % p
    assert (a * r + u * s - z) % p == 0 and (b * r + v * s - z * U) % p == 0
    j = (r * t0 + s * t1) % p
    k = 42
    for i in [2, 3, 4, 7, 17, 42, 43]:
        Z, X = ell(i)
        x, y = mul(i, P)
        assert math.gcd(Z, X, p) == 1
        assert (X * x.denominator - Z * x.numerator) % m == 0
    x, y = mul(k, P)
    assert val(-x / y, p) == 1 and ell(k)[0] == 0
    e_tan = red(-2 * x / y / p, p)
    e_coeff = pow(36 * e_tan, -1, p)
    e0 = (fermat(ell(k + 1)[0]) - fermat(ell(k)[1]) - 2 * k * ce) % p
    e = e_coeff * e0 % p
    assert (t0, t1, r, s, j, e0, e_coeff, e) == (35, 47, 78, 75, 30, 54, 59, 32)
    assert mixed == (0, 3021, 1580, 1698)
    print("Local correction logs / 83:", c)
    print("Mixed Kummer translation by 746 D1:", mixed)
    print(
        "J slopes for 746 D0 and 746 D1, coefficients, slope in x:", (t0, t1), (r, s), j
    )
    print("E slope for 42 P, coefficient, slope in x:", e0, e_coeff, e)
    print("J - 2 E:", (j - 2 * e) % p)
    return (j - 2 * e) % p


if __name__ == "__main__":
    assert direct() == 49
