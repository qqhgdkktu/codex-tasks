"""Exact antidegradability certificates for the qubit repetition restriction.

Run with Python 3.9+ (standard library only). Each row specifies a rational
maximizer x_j = min(P_j,r P_{m-j}) per string of Hamming weight j.
The program verifies feasibility, the optimality inequalities, and the sign
of the comparison with t^m, using rational arithmetic throughout.
"""

from fractions import Fraction as F
from math import comb


def require(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def compare_roots(u, v, target):
    """Sign of sqrt(u) + sqrt(v) - target for nonnegative rational arguments."""
    require(min(u, v, target) >= 0, "negative argument")
    delta = target**2 - u - v
    if delta < 0:
        return 1
    gap = 4 * u * v - delta**2
    return (gap > 0) - (gap < 0)


def certificate(m, t):
    """Return a rational multiplier r, number k of free layers, and sign.

    This routine covers the regime sum min(P_j,P_{m-j}) < a^m.
    For the other regime the symmetric optimum is a^m, always at least t^m.
    """
    require(isinstance(t, F) and 0 < t < 1 and m >= 1, (m, t))
    a, b = (1 + t) / 2, (1 - t) / 2
    P = [a ** (m - j) * b**j for j in range(m + 1)]
    n = [comb(m, j) for j in range(m + 1)]
    budget = a**m
    overlap = sum(n[j] * min(P[j], P[m - j]) for j in range(m + 1))
    require(overlap < budget, "use the symmetric case")
    for k in range(1, (m + 1) // 2 + 1):
        H = sum(n[j] * P[m - j] for j in range(k))
        G = budget - sum(n[j] * P[j] for j in range(k, m + 1))
        r = G / H
        if r >= 1 and P[k] <= r * P[m - k] and P[k - 1] > r * P[m - k + 1]:
            break
    else:
        raise ArithmeticError("no feasible active set")
    x = [min(P[j], r * P[m - j]) for j in range(m + 1)]
    require(sum(n[j] * x[j] for j in range(m + 1)) == budget, "budget")
    for j in range(m + 1):
        require(0 < x[j] <= P[j], "box constraints")
        require((x[j] < P[j]) == (j < k), "free layers")
        # Gradient = sqrt(x[m-j]/x[j]). Lagrange multiplier = 1/sqrt(r).
        require(r * x[m - j] >= x[j], "gradient below multiplier")
        if x[j] < P[j]:
            require(r * x[m - j] == x[j], "free gradient")
        if k <= j <= m - k:
            require(x[j] * x[m - j] == (a * b) ** m, "saturated product")
        if j < k:
            require(x[j] * x[m - j] == r * P[m - j] ** 2, "free product")
    count = sum(n[j] for j in range(k, m - k + 1))
    sign = compare_roots(count**2 * (a * b) ** m, 4 * G * H, t**m)
    return r, k, sign


def main():
    lo, hi = F("0.7048"), F("0.705")
    for q in (F("0.22139222157712458061741315580171"), F("0.22139222157712458061741315580172")):
        require(lo < 1 - 4 * q / 3 < hi, "Pauli probability conversion")
    require(certificate(1, F(2, 3))[2] == 0, "one-use equality")
    print("m  t  k  sign(maximum - t^m)  r")
    for m in range(1, 26):
        t = lo if m <= 12 else hi
        r, k, sign = certificate(m, t)
        require(sign == (-1 if m <= 12 else 1), (m, t, sign))
        print(m, t, k, sign, r)
    print("25 exact comparisons passed.")


if __name__ == "__main__":
    main()
