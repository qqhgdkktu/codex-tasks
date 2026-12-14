"""Exact check of the Schur formula in the finite-block proof.

Use independent indeterminates x and y for the ket and bra. On the input
(|0> + x|1>)^M (<0| + y<1|)^M, one output site has matrix

    B = [[lambda + nu*x*y, t*y], [t*x, nu + lambda*x*y]].

Its determinant is lambda*nu*(1+x*y)^2. In spin s/2, s=M-2*K, omit the
common multiplicity and (lambda*nu)^K. Evaluate between UNNORMALIZED
symmetric output layers j,h. Scale by d^s with t=T/d, nu=V/d, lambda=L/d.
All coefficients can now be compared as integers.

The direct path expands the four possible one-site entries of B. The other
path uses the proposed loss and compression formula with common b and v.
The test exercises small blocks, not the asymptotic error estimate.
"""

import unittest
from fractions import Fraction
from math import comb


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def direct_polynomial(s, K, j, h, T, V, L):
    """Coefficients of x^n y^(n-j+h), indexed by n, from det(B)^K B^s."""
    M = s + 2*K
    row = [0]*(M+1)
    # z sites have both bits equal to 1. w sites have two zero bits.
    for z in range(max(0, j+h-s), min(j, h)+1):
        w = s-j-h+z
        count = comb(s, j)*comb(j, z)*comb(s-j, h-z)
        off_diagonal = count*T**(j+h-2*z)
        # Expand (L + V*x*y)^w (V + L*x*y)^z (1+x*y)^(2*K).
        for a in range(w+1):
            for b in range(z+1):
                coeff = (off_diagonal*comb(w, a)*comb(z, b)
                         * L**(w-a+b)*V**(z-b+a))
                for u in range(2*K+1):
                    row[j-z+a+b+u] += coeff*comb(2*K, u)
    return row


def loss_and_compression(M, s, j, h, n, T, V):
    """The same coefficient from the two binomial kernels H and J.

    The square roots of the input and output layer sizes cancel the four
    denominators in sqrt(H_n H_m J_j J_h). The two copies of each remaining
    binomial coefficient under a square root give the four factors below.
    """
    value = 0
    for ell in range(s+1):
        P = s-ell
        weight = comb(s, ell)*T**P*V**ell
        for v in range(ell+1):
            b = n-j+v
            value += (weight*choose(M-P, b)*comb(ell, v)
                      * choose(P, j-v)*choose(P, h-v))
    return value


class SpinCoefficientTests(unittest.TestCase):
    def test_exact_matrix_units(self):
        for q in (Fraction(521, 2500), Fraction(259, 1250), Fraction(417, 2000)):
            t = 1-4*q/3
            # Twice the reduced denominator clears the factors of 1/2.
            d = 2*t.denominator
            T = 2*t.numerator
            V, L = (d-T)//2, (d+T)//2
            checked = 0
            for M in range(1, 10):
                for K in range(M//2+1):
                    s = M-2*K
                    for j in range(s+1):
                        for h in range(s+1):
                            row = direct_polynomial(s, K, j, h, T, V, L)
                            # Number differences must agree: n-m = j-h.
                            for n in range(max(0, j-h), min(M, M+j-h)+1):
                                m = n-j+h
                                context = (q, M, K, j, h, n, m)
                                got = loss_and_compression(M, s, j, h, n, T, V)
                                self.assertGreater(row[n], 0, context)
                                self.assertEqual(row[n], got, context)
                                checked += 1
            self.assertEqual(checked, 4280, q)


if __name__ == "__main__":
    unittest.main()
