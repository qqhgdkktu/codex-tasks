"""Small independent checks on the chart, family, and two sieve encodings."""
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
import unittest

from arithmetic import T, BOUNDARY, add, chart, linear, passes, psi
from verify import initial_mask, line_masks, reductions


def square(z):
    return z >= 0 and all(isqrt(k)**2 == k for k in (z.numerator, z.denominator))


def members(u, w):
    """The seven values of Paper 130 §2, specialized to b=1."""
    t = u*u
    assert w*w == 129*t*t+48*t+48
    p, q, s = 4-t, 2+t, 4+5*t
    m, ell = 1-t, 4-25*t
    k, e = 4+19*t+13*t*t, 1+t+t*t
    h = 32-72*t-36*t*t-59*t**3
    n = 4-21*t-75*t**2-52*t**3
    g = 8+42*t+9*t**2-107*t**3-87*t**4
    return (m*k/(3*u**3*p*q), p*p/(12*u*q),
            (h+t*s*w)/(8*u*p*q), (h-t*s*w)/(8*u*p*q),
            ell*q/(12*u*p), 24*u**3*q*(3*g+s*e*w)/(p*n*n),
            24*u**3*q*(3*g-s*e*w)/(p*n*n))


class TestKonavle(unittest.TestCase):
    def test_paper_example(self):
        u, w = F(1, 8), F(447, 64)
        xs = members(u, w)
        self.assertEqual(xs, tuple(map(F, (
            "328776/3655", "7225/1376", "2850/731", "26061/6880",
            "3311/2720", "11352/116365", "-231168/43941685"))))
        self.assertEqual([(i, j) for i, j in combinations(range(7), 2)
                          if not square(1+xs[i]*xs[j])], [(5, 6)])
        self.assertFalse(square(psi(u*u)))

    def test_boundary_degeneracy(self):
        for u, w in [(F(1), F(15)), (F(2), F(48)),
                     (F(1, 2), F(33, 4)), (F(1, 5), F(177, 25))]:
            for a, b in product((u, -u), (w, -w)):
                if abs(a) == 2:
                    self.assertEqual((4-a*a)**2 / (12*a*(2+a*a)), 0)
                    continue
                xs = members(a, b)
                self.assertTrue(0 in xs or len(set(xs)) != 7)

    def test_charts(self):
        # The first chart is 0/0 at this rational point.
        S = linear((1, 1, -1))
        self.assertEqual(S, (F(-624, 25), F(-8424, 125)))
        self.assertEqual(F(*chart(S)), F(1357, 4057))
        for t in product(range(-2, 3), repeat=3):
            A = linear(t)
            u = F(*chart(A))
            self.assertEqual(F(*chart(add(A, T))), -u)
            if A is not None and abs(u) != 1:
                x, y = A
                w = (2*(u-1)**2*x - 153*u*u - 72)/15
                self.assertEqual(w*w, 129*u**4 + 48*u**2 + 48)
                self.assertEqual(5*(u-1)*y, (51*u+24)*x + 936*(u+1))
            for p in (7, 17, 41, 101, 173):
                # If b = 0 modulo p, the leading term 2704 is a square.
                v = u.numerator
                b = u.denominator
                residue = psi(pow(v*pow(b, -1, p), 2, p)) % p if b % p else 2704 % p
                if residue in {j*j % p for j in range(p)}:
                    self.assertTrue(passes(linear(t, p), p))

    def test_compressed_masks(self):
        # Direct evaluation via the group law for every lift in small grids.
        for M, q, p in ((8, 3, 53), (24, 5, 131), (120, 7, 47)):
            mask = initial_mask(p, M, q)
            for t in ((1, 2, 3), (0, 0, 0), (M-1, 0, M-1)):
                expected = 0
                for bit, v in enumerate(product(range(q), repeat=3)):
                    lifted = tuple(x+M*y for x, y in zip(t, v))
                    if passes(linear(lifted, p), p):
                        expected |= 1 << bit
                self.assertEqual(mask(*t), expected)

    def test_line_masks(self):
        M, q, p = 55440, 13, 67
        a, b, make_masks = line_masks(p, M, q)
        for t in BOUNDARY:
            rows = make_masks(t)
            for i, j, k in product(range(q), repeat=3):
                lifted = tuple(x+M*y for x, y in zip(t, (i, j, k)))
                self.assertEqual((rows[(a*i+b*j) % q] >> k) & 1,
                                 passes(linear(lifted, p), p))

    def test_reject_bad_certificates(self):
        for p, m in ((49, 24), (43, 24), (53, 1)):
            with self.assertRaises(AssertionError):
                reductions(p, m)


if __name__ == "__main__":
    unittest.main()
