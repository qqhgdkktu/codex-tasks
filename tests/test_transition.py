"""Regression and cross-representation tests. The full determinant grids run separately."""

import ast
import contextlib
from fractions import Fraction as Q
import io
from pathlib import Path
import unittest

from audit import check_repetition as rep
from audit import transition as tr
from audit import algebraic, curvature, parity, pauli
from flint import ctx, fmpz


class ThreeUseTests(unittest.TestCase):
    def test_normalization_and_margin(self):
        self.assertEqual(tr.HI - tr.LO, Q(1, 10**32))
        self.assertEqual(tr.visibility(Q(1, 4)), Q(2, 3))
        self.assertLess(Q(15532, 10**36), tr.margin(tr.LO))
        self.assertLess(tr.margin(tr.LO), Q(15533, 10**36))
        self.assertLess(tr.margin(tr.HI), 0)
        self.assertLess(tr.margin(tr.LO, w=list(zip(*tr.W))), 0)
        self.assertGreater(tr.margin(Q("0.22139222")), 0)

    def test_bad_inputs(self):
        with self.assertRaises(ArithmeticError):
            tr.margin(float(tr.LO))
        with self.assertRaises(ArithmeticError):
            tr.margin(tr.LO, v=tr.U)
        with self.assertRaises(ArithmeticError):
            tr.margin(tr.LO, w=[[0] * 8] * 8)

    def test_lean_data(self):
        source = (Path(__file__).resolve().parents[1] / "formal/Transition.lean").read_text()
        mat = ast.literal_eval(source.split("List (List Int) := ")[1].split("  ((rows")[0])
        self.assertEqual([list(row) for row in tr.W], mat)
        for key, vec in [("u", tr.U), ("v", tr.V)]:
            data = source.split(f"def {key} : Vec := fun i => ")[1].split(".getD")[0]
            self.assertEqual(tuple(ast.literal_eval(data.replace("n", str(tr.N)))), vec)
        t = tr.visibility(tr.LO)
        for key, value in [
            ("p", t.numerator),
            ("d", t.denominator),
            ("n", tr.N),
            ("qNum", tr.LO.numerator),
        ]:
            self.assertIn(f"def {key} : Int := {value}\n", source)
        self.assertIn("def qDen : Int := 10^32\n", source)
        for name, value in zip(("gain", "cost"), tr.totals(tr.LO)[:2]):
            self.assertIn(f"{name} = {value} := by", source)

    def test_pauli(self):
        for q in (Q(1, 4), Q(1, 10), tr.LO, tr.HI):
            self.assertEqual(tr.totals(q), pauli.fixed(q))
        prior = pauli.optimized_margin(
            Q("0.22139222"), (0, 52, 52, 0, 52, 0, 0, 5), (-5, 0, 0, 72, 0, 72, 72, 0)
        )
        self.assertTrue(2576179 < 10**15 * prior < 2576180)

    def test_full_rank_anchor_and_symmetry(self):
        t = tr.visibility(tr.LO)
        parity.check_anchor(t)
        pair = parity.determinants(t, [5, 4, 0, -1])
        self.assertEqual(pair, parity.determinants(t, [1, -4, 5, 0]))

    def test_divided_differences(self):
        a = [fmpz(i**6 - 4 * i**2 + 1) for i in range(4)]
        self.assertEqual(parity.convert(parity.convert(a, True), False), [1, -4, 0, 1])
        with self.assertRaises(ArithmeticError):
            parity.convert([0, 0, 1], True)

    def test_curvature(self):
        with ctx.workprec(224), contextlib.redirect_stdout(io.StringIO()):
            curvature.verify()

    def test_discriminant(self):
        with contextlib.redirect_stdout(io.StringIO()):
            coeff = algebraic.polynomial()
            algebraic.isolate(coeff)
            algebraic.irreducible(coeff)
            self.assertEqual(Q(-coeff[0], coeff[-1]), Q(-44984533, 29481303810392064))
            with self.assertRaises(ArithmeticError):
                algebraic.irreducible([0] * 88)

    def test_lengths(self):
        self.assertEqual(rep.certificate(1, Q(2, 3))[-1], 0)
        for m in range(1, 26):
            for t in (Q("0.7048"), Q("0.705"), tr.visibility(tr.LO), tr.visibility(tr.HI)):
                self.assertEqual(rep.certificate(m, t)[-1], 1 if m >= 13 else -1)

    def test_radical_sign(self):
        for a, b in [(0, 0), (1, 0), (3, 7)]:
            for c in range(15):
                self.assertEqual(rep.compare_roots(a * a, b * b, c), (a + b > c) - (a + b < c))
        with self.assertRaises(ArithmeticError):
            rep.compare_roots(1, -1, 0)


if __name__ == "__main__":
    unittest.main()
