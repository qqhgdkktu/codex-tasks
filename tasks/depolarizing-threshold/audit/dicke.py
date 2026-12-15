"""Finite Dicke transfer: exact checks of the scalar inequalities.

Python standard library only. Spectral inputs are proved separately by edge.py.
The analytic steps connecting these inequalities are given in the paper.
"""

from fractions import Fraction as F
from itertools import pairwise
from math import comb

EDGE, DIRECT = F(7213, 10000), F(361, 500)
# center, N, upper first and second factorial (binomial) moments, root,
# negative mean, coefficient after adding all remainders.
PROFILES = {
    960: (2100, F(961), 461000, F(411), F(339), 760),
    800: (1900, F("800.01"), 320000, F("342.60"), F("282.17"), 625),
    550: (1350, F("550.01"), 151250, F(236), F("194.08"), 431),
}
LIMIT_A = (F(832, 1000), F(1099, 1000), F(36403, 100000), 0, 0)
LIMIT_B = (F(28, 100), F(35235, 100000), 0, 0, 0)
SCALE = 1 << 72


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def p(t, n, u, v):
    """Joint amplitude coefficient. u survivors, v additions."""
    b, m = n - u, u + v
    a = 2 * t / (1 + t)
    r, T = 1 - a, t * a
    x = 1 / t - 1 / (1 + t) + u / t - b * a / (1 - T)
    y = -2 * u / a + b * t / (1 - T) + v / r
    xx = -(1 + u) / t**2 + 1 / (1 + t) ** 2 - b * a**2 / (1 - T) ** 2
    yy = -2 * u / a**2 - b * t**2 / (1 - T) ** 2 - v / r**2
    h = (
        1 / t
        - 2 / (1 + t)
        - 2 * comb(u, 2) / T
        - comb(b, 2) / (1 - T)
        + comb(n, 2)
        - comb(v, 2) / (t * r)
        + comb(m, 2) / t
    )
    return (
        h / 2 + (1 - t * t) * (2 * xx + x * x) / 8 + r * a * (2 * yy + y * y) / (8 * t)
    )


def newton(values):
    """Forward differences at zero."""
    while values:
        yield values[0]
        values = [b - a for a, b in pairwise(values)]


def conditional(t, n, power):
    """Sum over v by negative binomial moments and over u by a finite sum."""
    a = 2 * t / (1 + t)
    T = t * a
    out = F(0)
    for u in range(n + 1):
        cs = newton([p(t, n, u, v) ** power for v in range(2 * power + 1)])
        term = sum(c * comb(u + j, j) * ((1 - a) / a) ** j for j, c in enumerate(cs))
        out += comb(n, u) * T**u * (1 - T) ** (n - u) * term
    return out


def coefficients(t):
    # The degree bound in n is proved by factorial moments in the paper.
    A = tuple(newton([conditional(t, n, 2) for n in range(5)]))
    B = tuple(newton([-conditional(t, n, 1) for n in range(5)]))
    for cs, lim in [(A, LIMIT_A), (B, LIMIT_B)]:
        check(
            all(0 <= x <= z for x, z in zip(cs, lim, strict=True)), "moment coefficient"
        )
    return A, B


def weights(n, mu=800):
    """Bounds on SCALE times the unnormalized probability for the indicated comb."""
    check(0 <= n < PROFILES[mu][0] and n % 3 < 2, "input support")
    # An extra factor exp(-1) cancels within each residue.
    if mu == 960:
        x = (1 + F(10000 * (n - mu) ** 2, 2 * 97**2 * mu)) / 1024
    else:
        x = (1 + F(625 * (n - mu) ** 2, 1152 * mu) - F(2, 5) ** (n + 1)) / 1024
    k = (x.numerator * SCALE) // x.denominator
    check(0 <= k < SCALE, "alternating series endpoints")

    # T_17((k+1)/SCALE) <= exp(-x) <= T_16(k/SCALE)
    def taylor(j, d):
        y = F(j, SCALE)
        w = F(1)
        for i in range(d, 0, -1):
            w = 1 - y * w / i
        return w * SCALE

    lo = taylor(k + 1, 17).__floor__()
    hi = taylor(k, 16).__ceil__()
    check(0 <= lo <= hi, "initial exponential interval")
    for _ in range(10):
        lo, hi = (lo * lo) // SCALE, (hi * hi + SCALE - 1) // SCALE
    return lo, hi


def moments(mu):
    nin, mean, pair, *_ = PROFILES[mu]
    result = []
    for i in (0, 1):
        vals = [(n, *weights(n, mu)) for n in range(i, nin, 3)]
        mass = sum(a for n, a, b in vals)
        check(mass > 0, "positive normalization")
        result.append(
            [F(sum(b * comb(n, j) for n, a, b in vals), mass) for j in (1, 2)]
        )
    first, pairs = [(x + y) / 2 for x, y in zip(*result, strict=True)]
    check(first < mean and pairs < pair, "comb moments")
    return first, pairs


def analytic_constants():
    # M >= 10^100. On the good box each affine/bilinear factor exceeds 1/10.
    # The displacement radius is h^(23/50); log derivatives are bounded termwise.
    h = F(1, 10**100)
    check(F("0.719") * F("0.155") - 10000 * h > F("0.1"), "smallest population")
    check(2 + 2 * (2099 + 9999) < 25000, "factor count")
    C = 10**5
    for j, b in enumerate([C, C * C + 10, 2 * C**3 + 30 * C], 1):
        check(25000 * b < 10 ** (10 * j), "log derivative")
    check(
        1 + 6 * 10**11 + 18 * 10**22 < 10**24, "global bound for the Taylor polynomial"
    )
    check(3 * 10**10 * F(1, 10**46) < 1, "bound on the log ratio")
    # Chain rule for exp(G/2), using exp(1/2) < 2.
    for j, factor in enumerate([F(1, 2), F(3, 4), F(11, 8)], 1):
        check(2 * factor * 10 ** (10 * j) < 10 ** (11 * j), "amplitude derivatives")
    check(F(27, 6) < 5, "cubic remainder coefficient")
    check(411 * F(1, 10**1200) < F(1, 1000), "omitted mean")
    check(10**240 * F(1, 10**2400) < F(1, 10**800), "uniform tail budget")
    # At M=10^100, exp(-5*10^7) < 2^(-5*10^7); derivative is negative thereafter.
    check(
        4 * 10**600 < 2**2010 and 2010 < 5 * 10**7 and 10**8 > 6 * 25,
        "failure probability",
    )
    check(
        F(5, 3) * 5**2100 * F(2, 5) ** 10000 < F(1, 10**2400), "negative binomial tail"
    )
    rel = (
        F(5 * 10**33, 10**38)
        + F(3 * 10**22, 10**46)
        + F(5 * 10**22, 10**50)
        + 10**24 * h**5
        + h**2
    )
    check(rel < F(1, 1000), "remainder")
    for mu, (_, mean, pairs, rms, minus, k) in PROFILES.items():
        first, second = moments(mu)
        print("mu =", mu, "upper bounds E[n], E[binom(n,2)]", first, second)
        rhs = LIMIT_A[0] + LIMIT_A[1] * mean + LIMIT_A[2] * pairs
        lhs = LIMIT_B[0] + LIMIT_B[1] * mean
        check(rhs < rms**2 and lhs < minus, "moment bounds")
        check(rms + minus + F("0.003") + F(1, 10**800) < k, "absorb errors")
        print("E[P^2] <=", rhs, " -E[P] <=", lhs, " K =", k)


def budget(M, k, j, delta, gap, rate):
    """Here 2^(-j) <= e=k/M < 1/3 and g(e) <= (j+4)e."""
    check(10**100 <= M <= 10**240, "length outside theorem")
    e = F(k, M)
    check(F(1, 2**j) <= e < F(1, 3), "logarithmic bound")
    slack = delta - (j + 4) * e
    check(slack > gap > 0 and gap / M >= rate >= 0, "nonpositive budget")
    return slack


def main():
    for t in (EDGE, DIRECT):
        A, B = coefficients(t)
        print("t =", t)
        print("E[P^2 | n] coefficients", *A)
        print("E[-P | n] coefficients", *B)
    analytic_constants()
    for M, k, j, delta, gap, rate in CASES:
        slack = budget(M, k, j, delta, gap, rate)
        prefix = str(M).rstrip("0")
        print(
            f"M = {prefix}e{len(str(M)) - len(prefix)}, K = {k}, j = {j}, "
            f"slack/gap = {slack / gap} > 1"
        )
    print("PASS. Spectral premises are verified separately.")


CASES = (
    (10**232, 760, 762, F("7.15e-227"), F("1e-227"), 0),
    (42 * 10**138, 431, 456, F("4.80420e-135"), F("8e-137"), 0),
    (84 * 10**138, 431, 457, F("4.80420e-135"), F("2.438e-135"), F("2.9e-275")),
    (7 * 10**198, 625, 652, F("5.98573e-194"), F("1e-195"), 0),
    (14 * 10**198, 625, 653, F("5.98573e-194"), F("3e-194"), F("2e-393")),
    (84 * 10**196, 625, 649, F("4.88319e-193"), F("2e-195"), 0),
    (17 * 10**197, 625, 650, F("4.88319e-193"), F("2.47e-193"), F("1.45e-391")),
)


if __name__ == "__main__":
    main()
