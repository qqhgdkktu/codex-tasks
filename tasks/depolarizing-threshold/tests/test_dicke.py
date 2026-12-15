"""Independent regression checks. Small-system tests do not prove the uniform bound."""

import math
import unittest
from fractions import Fraction as F
from math import comb

from flint import arb as R
from flint import ctx

from audit import dicke as d
from audit import dicke_alternative as alt
from audit import edge


def direct(t, n, b, v):
    """Use normalized Taylor coefficients of the PRODUCT, without log derivatives.
    The five entries are x, xx, y, yy and h coefficients (including factorials).
    Mixed terms have zero expectation to first order."""
    r = (1 - t) / (1 + t)
    T = t * (1 - r)
    m = n - b + v
    u = n - b
    X = XX = Y = YY = H = F(0)

    def multiply(base, dx, dy, dh, inv=False):
        nonlocal X, XX, Y, YY, H
        dx, dy, dh = [F(k) / base for k in (dx, dy, dh)]
        s = -1 if inv else 1
        XX += s * X * dx + (dx * dx if inv else 0)
        YY += s * Y * dy + (dy * dy if inv else 0)
        X += s * dx
        Y += s * dy
        H += s * dh

    multiply(t, 1, 0, 1)
    multiply(1 + t, 1, 0, 2, True)
    # H times J as falling factorials
    for _ in range(2):
        for i in range(u):
            multiply(T, 1 - r, -t, -i)
    for i in range(b):
        multiply(1 - T, r - 1, t, -i)
    for i in range(n):
        multiply(F(1), 0, 0, -i, True)
    for i in range(v):
        multiply(t * r, r, t, -i)
    for i in range(m):
        multiply(t, 1, 0, -i, True)
    A = (
        H / 2
        + (XX / 2 - X * X / 8) * (1 - t**2)
        + (YY / 2 - Y * Y / 8) * r * (1 - r) / t
    )
    B = (X * X * (1 - t**2) + Y * Y * r * (1 - r) / t) / 4
    return A, B


def spin_small():
    """Calculate the finite-spin transfer on random purifications in two ways.
    First apply the channel to M individual qubits in the computational basis,
    then use total angular momentum. Second use H,J from Sec. 5. No asymptotics."""
    from itertools import product

    import numpy as np

    rng = np.random.default_rng(20261215)
    worst = 0
    for M, t, D in [
        (m, t, cutoff)
        for m in range(1, 7)
        for t, cutoff in [(0.7213, 2), (0.722, 3), (0.722, 8)]
    ]:
        dim = 2**M
        kets = np.arange(dim)
        nums = np.array([i.bit_count() for i in kets])
        a = rng.standard_normal((2, M + 1)) + 1j * rng.standard_normal((2, M + 1))
        a /= np.linalg.norm(a)
        ref = a @ a.conj().T
        psi = a[:, nums] / np.sqrt([comb(M, int(n)) for n in nums])
        rho = np.outer(psi.ravel(), psi.ravel().conj())
        lower = np.zeros((dim, dim))
        for bit in range(M):
            z = 2**bit
            f = np.arange(2 * dim) ^ z
            ids = np.arange(2 * dim) & z
            rho = np.where(
                ids[:, None] == ids[None, :],
                (1 + t) / 2 * rho + (1 - t) / 2 * rho[f][:, f],
                t * rho,
            )
            ix = kets[(kets & z) == 0]
            lower[ix + z, ix] = 1

        # Find every highest-weight subspace, and lower each vector coherently.
        def pack(out, D=D, ref=ref):
            ret = out.reshape(2, D, 2, D)
            return np.concatenate(
                [out.ravel(), (ref - np.trace(ret, axis1=1, axis2=3)).ravel()]
            )

        lhs = np.zeros((2 * D, 2 * D), complex)
        for k in range(M // 2 + 1):
            s = M - 2 * k
            ix = np.flatnonzero(nums == k)
            _, _, vh = np.linalg.svd(lower.T[:, ix], full_matrices=True)
            rank = comb(M, k) - (comb(M, k - 1) if k else 0)
            for vec in vh[-rank:]:
                isom = np.zeros((dim, D))
                isom[ix, 0] = vec
                for m in range(1, min(D, s + 1)):
                    isom[:, m] = lower @ isom[:, m - 1] / math.sqrt(m * (s - m + 1))
                iso = np.kron(np.eye(2), isom)
                lhs += iso.T @ rho @ iso
        rhs = np.zeros_like(lhs)
        r = (1 - t) / (1 + t)
        for k in range(M // 2 + 1):
            s = M - 2 * k
            w = (
                comb(M, k)
                * ((1 - t) / 2) ** k
                * ((1 + t) / 2) ** (M - k)
                * (s + 1)
                / (M - k + 1)
            )
            for l in range(s + 1):
                N = s - l
                w2 = w * comb(s, l) * r**l * (1 - r) ** (s - l)
                for b, v in product(range(M - N + 1), range(l + 1)):
                    z = np.zeros((2, D), complex)
                    for u in range(min(N + 1, D - v)):
                        n = u + b
                        m = u + v
                        H = comb(N, u) * comb(M - N, b) / comb(M, n)
                        J = comb(N, u) * comb(l, v) / comb(s, m)
                        z[:, m] = math.sqrt(H * J) * a[:, n]
                    rhs += w2 * np.outer(z.ravel(), z.ravel().conj())
        worst = max(worst, float(np.max(abs(pack(lhs) - pack(rhs)))))
    return worst


def kraus(t, g, length):
    """Build the whole retained state on small cutoffs without convolutions."""
    a = 2 * t / (1 + t)
    r = 1 - a
    T = t * a
    out = [[R(0) for _ in range(2 * length)] for _ in range(2 * length)]
    for b in range(len(g)):
        for v in range(length):
            row = []
            for n in range(b, len(g)):
                m = n - b + v
                if n % 3 == 2 or m >= length:
                    continue
                q = (
                    comb(n, b)
                    * T ** (n - b)
                    * (1 - T) ** b
                    * comb(m, v)
                    * a ** (n - b + 1)
                    * r**v
                )
                row.append(((n % 3) * length + m, g[n] * q.sqrt()))
            for i, x in row:
                for j, y in row:
                    out[i][j] += x * y
    return out


class TestDicke(unittest.TestCase):
    def test_exact_factors(self):
        for t in (d.EDGE, d.DIRECT):
            points = [
                (n, b, v) for n in range(6) for b in range(n + 1) for v in range(6)
            ]
            points += [
                (800, 0, 0),
                (800, 800, 4),
                (800, 310, 144),
                (2099, 2098, 9998),
                (2099, 0, 7900),
            ]
            for n, b, v in points:
                self.assertEqual(direct(t, n, b, v)[0], d.p(t, n, n - b, v))

    def test_newton(self):
        for t in (d.EDGE, d.DIRECT):
            A, B = d.coefficients(t)
            for n in (0, 1, 2, 3, 4, 8, 17):
                # Full binomial sum with the polynomial P itself.
                self.assertEqual(
                    sum(a * comb(n, k) for k, a in enumerate(A)), d.conditional(t, n, 2)
                )
                self.assertEqual(
                    sum(b * comb(n, k) for k, b in enumerate(B)),
                    -d.conditional(t, n, 1),
                )
                # Normalization of the uncompressed model to first order.
                T = 2 * t * t / (1 + t)
                total = F()
                for u in range(n + 1):
                    vals = [
                        2 * x + y for x, y in (direct(t, n, n - u, v) for v in range(3))
                    ]
                    terms = sum(
                        x * comb(u + j, j) * ((1 - t) / (2 * t)) ** j
                        for j, x in enumerate(d.newton(vals))
                    )
                    total += comb(n, u) * T**u * (1 - T) ** (n - u) * terms
                self.assertEqual(total, 0)

    def test_small_spins(self):
        self.assertLess(spin_small(), 2e-14)

    def test_convolution(self):
        with ctx.workprec(320):
            for t in (R(7213) / 10000, R(361) / 500):
                for n, m in [(9, 12), (15, 8)]:
                    g = edge.amplitudes(n)
                    table = edge.offsets(t, g, m)
                    translated = alt.shifted(g, t, m)
                    self.assertEqual(set(translated), {(y, x) for x, y in table})
                    for (i, offset), values in table.items():
                        for z, w in zip(values, translated[offset, i], strict=True):
                            self.assertTrue(z.overlaps(w))
                    raw = kraus(t, g, m)
                    for i in range(2 * m):
                        for j in range(2 * m):
                            x = edge.entry(table, *divmod(i, m), *divmod(j, m))
                            self.assertTrue(x.overlaps(raw[i][j]))
                            self.assertLess(x.rad(), R("1e-80"))
                    for c in range(3):
                        marginal, joint = edge.blocks(table, m, c)
                        rows = list(range(c, m, 3))
                        ix = [k for k in range(2 * m) if (k % m - k // m) % 3 == c]
                        self.assertEqual(len(ix), joint.nrows())
                        for i, j in enumerate(ix):
                            for k, l in enumerate(ix):
                                self.assertTrue(joint[i, k].overlaps(raw[j][l]))
                        for i, j in enumerate(rows):
                            for k, l in enumerate(rows):
                                self.assertTrue(
                                    marginal[i, k].overlaps(
                                        raw[j][l] + raw[m + j][m + l]
                                    )
                                )

    def test_weights(self):
        with ctx.workprec(320):
            for mu, (size, *_) in d.PROFILES.items():
                amp = edge.amplitudes(size, mu)
                if mu == 550:
                    for x, y in zip(amp, alt.input_vector(), strict=True):
                        self.assertTrue(x.overlaps(y))
                for i in (0, 1):
                    self.assertTrue((2 * sum(x**2 for x in amp[i::3])).contains(1))
                    for n in range(i, size, 3):
                        lo, hi = d.weights(n, mu)
                        sd = R(24) / 25 * R(mu).sqrt()
                        logw = (
                            -((R(n - mu) / sd) ** 2) / 2 + 2 * (R(2) / 5) ** n / 5 - 1
                        )
                        if mu == 960:
                            logw = (
                                -((R(n - mu) / (R(97) / 100 * R(mu).sqrt())) ** 2) / 2
                                - 1
                            )
                        val = logw.exp() * d.SCALE
                        self.assertTrue(lo < val < hi)
                for j, limit in enumerate(d.moments(mu), 1):
                    actual = sum(comb(n, j) * x * x for n, x in enumerate(amp))
                    self.assertLess(actual, R(limit.numerator) / limit.denominator)

    def test_exact_spin_mass(self):
        # Trace over an entire spin, including every addition v.
        for t in (d.EDGE, d.DIRECT):
            nu = (1 - t) / 2
            r = (1 - t) / (1 + t)
            for M in range(1, 13):
                masses = [F(0)] * (M + 1)
                for k in range(M // 2 + 1):
                    s = M - 2 * k
                    pk = (
                        comb(M, k) * nu**k * (1 - nu) ** (M - k) * (s + 1) / (M - k + 1)
                    )
                    for ell in range(s + 1):
                        L = s - ell
                        w = pk * comb(s, ell) * r**ell * (1 - r) ** L
                        for u in range(L + 1):
                            v_mass = sum(
                                F(comb(L, u) * comb(ell, v), comb(s, u + v))
                                for v in range(ell + 1)
                            )
                            self.assertEqual(v_mass, F(s + 1, L + 1))
                            for b in range(M - L + 1):
                                masses[u + b] += (
                                    w
                                    * F(comb(L, u) * comb(M - L, b), comb(M, u + b))
                                    * v_mass
                                )
                self.assertEqual(masses, [F(1)] * (M + 1))

    def test_spectral_residual(self):
        from contextlib import redirect_stdout
        from io import StringIO

        # The eigenvalues are 1/2, 1/4 and zero. The unnormalized entropy is one bit.
        with ctx.workprec(704), redirect_stdout(StringIO()):
            mat = alt.Matrix([[3, 1, 0], [1, 3, 0], [0, 0, 0]]) / 8
            ent, rk = alt.entropy(mat)
            self.assertEqual(rk, 2)
            self.assertLess(abs(ent - 1), R("1e-150"))
            numbers = edge.low_rank(mat, R("1e-160"))
            self.assertEqual(len(numbers), 2)
            for num, exact in zip(sorted(numbers), [R(1) / 4, R(1) / 2], strict=True):
                self.assertTrue(num <= exact and exact - num < R("1e-150"))
            with self.assertRaisesRegex(ArithmeticError, "spectral residual"):
                alt.entropy(alt.Matrix([[1, 0], [0, -1]]) / 8)

    def test_parameters_across_proofs(self):
        # Connect the exact scalar inequalities to the correct spectral premise.
        mapping = {
            "compact": (F("0.2085"), 550, 1350, 1155, (42 * 10**138, 84 * 10**138)),
            "edge": (F("0.209025"), 800, 1900, 1629, (7 * 10**198, 14 * 10**198)),
            "direct": (F("0.2085"), 800, 1900, 1629, (84 * 10**196, 17 * 10**197)),
            "baseline": (F("0.2085"), 960, 2100, 1950, (10**232,)),
        }
        budgets = {row[0]: row[1:] for row in d.CASES}
        self.assertEqual(len(budgets), len(d.CASES))
        for name, (q, center, N, D, lengths) in mapping.items():
            t, mu, nout, dout, _, _, lo, hi = edge.CASES[name]
            self.assertEqual(F(t, 10000), 1 - 4 * q / 3)
            self.assertIn(F(t, 10000), (d.EDGE, d.DIRECT))
            self.assertEqual((mu, nout, dout), (center, N, D))
            self.assertEqual(d.PROFILES[mu][0], N)
            self.assertLessEqual(N, 2100)
            self.assertLessEqual(D, 10000)
            self.assertLess(F(lo), F(hi))
            for M in lengths:
                k, j, delta, gap, rate = budgets.pop(M)
                self.assertEqual(d.PROFILES[mu][-1], k)
                self.assertTrue(0 < delta <= F(lo))
                self.assertEqual(rate > 0, len(lengths) == 2 and M == lengths[1])
                d.budget(M, k, j, delta, gap, rate)
        self.assertEqual(budgets, {})
        self.assertEqual((alt.N, alt.D), mapping["compact"][2:4])

    def test_guardrails(self):
        for M, k, j, delta, gap, rate in d.CASES:
            d.budget(M, k, j, delta, gap, rate)
            with self.assertRaisesRegex(ArithmeticError, "logarithmic"):
                d.budget(M, k, j - 1, delta, gap, rate)
            with self.assertRaisesRegex(ArithmeticError, "nonpositive"):
                d.budget(M, k, j, delta / 4, gap, rate)
        with self.assertRaisesRegex(ArithmeticError, "sector coverage"):
            edge.enclose([(0, "", []), (1, "", []), (1, "", [])], 1155)
        with self.assertRaisesRegex(ArithmeticError, "input support"):
            d.weights(800)


if __name__ == "__main__":
    unittest.main()
