"""Finite checks for notes/extension-distance.md. No asymptotic inference."""

import math
import unittest
from fractions import Fraction as F
from itertools import product


def matmul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def add(a, b, scale=1):
    return [[x + scale*y for x, y in zip(r, s)] for r, s in zip(a, b)]


def binomial_cdf(n, u, k):
    """Sum relative probabilities from the mode to avoid endpoint underflow."""
    mode = int((n+1)*u)
    odds = u/(1-u)
    weights = [0.0]*(n+1)
    weights[mode] = 1.0
    for j in range(mode, 0, -1):
        weights[j-1] = weights[j] * j / ((n-j+1)*odds)
    for j in range(mode, n):
        weights[j+1] = weights[j] * (n-j)*odds / (j+1)
    return math.fsum(weights[:k+1])/math.fsum(weights)


def finite_bounds(n, c):
    """Equations (4) and (1) at q=1/4-c/sqrt(n), in floating point."""
    q = 0.25-c/math.sqrt(n)
    r = 0.75*(math.sqrt(1-q)-math.sqrt(q/3))**2
    cross = math.log((1-q)/(1-r))
    k = math.floor(n*cross/(cross+math.log(r/q)))
    upper = 0.5*(binomial_cdf(n, q, k)-binomial_cdf(n, r, k))
    p = 0.75+n**(-0.6)
    t = n**(-0.3)
    h = t + math.asinh(math.sinh(t)/2)
    accepted = binomial_cdf(n, q, n-math.ceil(n*p))
    lower = accepted-0.5-0.5*math.exp(n*(h-2*p*t))
    return lower, upper


def dicke_overlap_sq(n, i, j):
    """Squared count-state matrix element of H^tensor n from the note.

    Fix one string with i successes and sum over all strings with j successes.
    The number of simultaneous successes is l. Pull the common sqrt(3)
    factor out before squaring to keep every operation rational.
    """
    s = sum((-1)**(n-i-j+l) * 3**((i+j)//2-l)
            * math.comb(i, l)*math.comb(n-i, j-l)
            for l in range(max(0, i+j-n), min(i, j)+1))
    return F(math.comb(n, i)*3**((i+j)%2)*s*s, math.comb(n, j)*4**n)


def success_law(n, q):
    return [math.comb(n, i)*(1-q)**i*q**(n-i) for i in range(n+1)]


class DistanceTests(unittest.TestCase):
    def test_asymmetric_marginals(self):
        # Unnormalized coefficients a,b avoid all irrational amplitudes.
        bits = range(2)
        for a, b in [(1, 0), (1, 1), (2, 1), (101, 100)]:
            d = a*a + b*b + a*b

            def v(i, x, y, e):
                return a*(x == i and y == e) + b*(y == i and x == e)

            for i, j, x, y in product(bits, repeat=4):
                first = sum(v(i, x, z, e)*v(j, y, z, e)
                            for z, e in product(bits, repeat=2))
                second = sum(v(i, z, x, e)*v(j, z, y, e)
                             for z, e in product(bits, repeat=2))
                for coeff, s in [(first, b), (second, a)]:
                    # Each marginal has replacement probability s^2/d.
                    self.assertEqual(coeff, 2*(d-s*s)*(i == x and j == y)
                                     + s*s*(i == j and x == y))

    def test_two_projectors_and_singular_values(self):
        basis = list(product(range(2), repeat=3))
        ident = [[int(u == v) for v in basis] for u in basis]
        p = [[F(i == a and j == x and b == y, 2) for j, x, y in basis]
             for i, a, b in basis]
        q = [[F(i == b and j == y and a == x, 2) for j, x, y in basis]
             for i, a, b in basis]
        self.assertEqual(matmul(p, p), p)
        self.assertEqual(matmul(q, q), q)
        self.assertEqual(matmul(matmul(p, q), p),
                         [[x/4 for x in row] for row in p])
        for z in [F(101, 100), F(3, 2), F(2), F(11)]:
            # z=exp(t). Check the polynomial of the squared singular values
            # directly in dimension eight, without choosing the two planes.
            g = matmul(add(ident, p, z-1), add(ident, q, z-1))
            s = matmul(list(zip(*g)), g)
            tr = 2*z*z + (z*z-1)**2/4
            self.assertEqual(sum(s[i][i] for i in range(8)), 4+2*tr)
            plane_poly = add(add(matmul(s, s), s, -tr), ident, z**4)
            self.assertEqual(matmul(add(s, ident, -1), plane_poly), [[0]*8]*8)

    def test_binomial_probabilities(self):
        for n in (1, 3, 10, 32):
            for q in (F(1, 4), F(2, 5), F(3, 4)):
                acc = F(0)
                for k in range(n+1):
                    acc += math.comb(n, k)*q**k*(1-q)**(n-k)
                    self.assertAlmostEqual(binomial_cdf(n, float(q), k),
                                           float(acc), delta=2e-15)

    def test_fixed_noise_exponent_bounds(self):
        for n in (1, 2, 5, 10):
            overlaps = [[dicke_overlap_sq(n, i, j) for j in range(n+1)]
                        for i in range(n+1)]
            for row in overlaps:
                self.assertEqual(sum(row), 1)
            for k in (4, 5, 11, 101):
                # q=3/(k^2+3) makes eta, exp(2t) and exp(h(t)) rational.
                q = F(3, k*k+3)
                eta = F(k*k+6*k-3, 2*(k*k+3))
                z = F(k*(k-1), k+3)
                norm = F(k-1, 2)
                self.assertEqual(norm**2 - (z-1)*norm/2 - z, 0)
                self.assertEqual(norm*(q+(1-q)/z), eta)
                p = success_law(n, q)
                # Lower estimate from (7)-(8) for a doubled block, using
                # only one matrix element in each exact-count subspace.
                lo = sum(p[i]*p[j]*overlaps[i][j]
                         for i, j in product(range(n+1), repeat=2))/2
                hi = sum(prob/(1+z**i/norm**(2*n))
                         for i, prob in enumerate(success_law(2*n, q)))
                self.assertLessEqual(eta**(2*n)/(2*(n+1)**2), lo)
                self.assertLessEqual(lo, hi)
                self.assertLessEqual(hi, eta**(2*n))

    def test_gaussian_window_consistency(self):
        # Regression values for the two finite-block inequalities only.
        c = 0.35
        target = 0.5*math.erf(4*c/math.sqrt(6))
        for n in (256, 4096, 65536):
            lo, hi = finite_bounds(n, c)
            self.assertLessEqual(lo, hi)
            self.assertLessEqual(hi, 0.5)
            self.assertAlmostEqual(hi, target, delta=0.4/math.sqrt(n))
        self.assertAlmostEqual(lo, 0.0172759910151, delta=1e-10)
        self.assertAlmostEqual(hi, 0.2907502014753, delta=1e-10)


if __name__ == "__main__":
    unittest.main()
