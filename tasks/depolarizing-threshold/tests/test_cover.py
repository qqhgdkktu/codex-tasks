"""Geometric identities, matrix assembly, precision and failure paths."""

import itertools
from fractions import Fraction as F
from functools import reduce
from pathlib import Path
import subprocess
import tempfile
import unittest

import numpy as np

from audit import run_cover as run
from audit.alternative.basis import stream
from audit.transition import LO, HI, visibility


def kron(*operators):
    return reduce(np.kron, operators)


def pair(v):
    x = np.eye(8, dtype=int)[:, [1, 2, 4, 7]] @ v
    return np.stack((x, x[::-1]), axis=1)


I = np.eye(2, dtype=int)
X = np.array([[0, 1], [1, 0]])
Z = np.diag([1, -1])
J = Z @ X
H = np.array([[1, 1], [1, -1]])  # unnormalized in this file


class Geometry(unittest.TestCase):
    def test_magic_basis_and_svd_diagonal(self):
        magic = np.array([[1, 1j, 0, 0], [0, 0, 1j, 1], [0, 0, 1j, -1], [1, -1j, 0, 0]])
        same = np.testing.assert_array_equal
        same(magic.conj().T @ magic, 2 * np.eye(4))
        same(kron(J, J) @ magic.conj(), magic)
        for v in np.eye(4, dtype=int):
            a, b, c, d = v
            x, y = pair(v).T
            same(kron(J, J, J) @ x, y)
            same(kron(J, J, J) @ y, -x)
            psi = np.stack((y, x), axis=1).reshape(4, 4)
            same(magic @ np.diag([d + a, a - d, -b - c, b - c]) @ magic.T, 2 * psi)

    def test_signed_lifts_and_walsh(self):
        U = kron(Z, Z, I)
        walsh = kron(H, H)
        M = np.array([[1, -1], [-1, -1]])
        # Rows 2 and 3 of H tensor H appear in swapped order.
        walsh = walsh[[0, 2, 1, 3]]
        for v in np.eye(4, dtype=int):
            np.testing.assert_array_equal(
                -U @ kron(H, H, H) @ U @ pair(v), pair(walsh @ v) @ M
            )
            for signs in itertools.product([1, -1], repeat=4):
                for k in (1, -1, 1j, -1j):
                    if k * k != np.prod(signs):
                        continue
                    a = signs[3] / k
                    B = kron(*(np.diag([1, a * e]) for e in signs[2::-1]))
                    np.testing.assert_array_equal(
                        B @ pair(v), a * pair(v * np.array(signs)) @ np.diag([1, k])
                    )

    def test_extremal_ray_is_on_the_y_axis(self):
        S = np.diag([1, -1j])
        for a, b in ((1, 0), (0, 1)):
            v = np.array([a, a, a, b])
            target = np.array([3 * a + b, a - b, a - b, a - b])
            np.testing.assert_array_equal(
                1j * kron(X @ S @ H, X @ S @ H, S @ H) @ pair(v)[:, 0],
                pair(target) @ np.array([1, 1j]),
            )

    def test_precision_in_both_bases(self):
        for q in (LO, HI):
            self.assertEqual(int(visibility(q) * 2**40), 774947198545)
        self.assertGreater(
            F(1, 2**17) - 63 * (F(2 * 2**36, 2**64) + F(1, 2**30)), F(1, 2**18)
        )
        self.assertLess(126 * (F(1, 2**33) + F(61, 2**48) + F(24, 10**32)), F(1, 2**26))
        self.assertGreater(F(1, 2**20) - 8 * F(1, 2**26), F(1, 2**21))

    def test_reject_incomplete_or_corrupt_transcripts(self):
        data = (run.EVIDENCE / "matrix-units.txt").read_text()
        leaves = [
            int(x.split()[3])
            for x in (run.EVIDENCE / "cover.txt").read_text().splitlines()[:-1]
        ]
        run.check_second(data, leaves)
        for bad in (
            data.split("\n", 1)[1],
            data.replace("-1 0 ", "-1 1 ", 1),
            data[: data.rindex(" ", 0, data.rindex(" /"))] + f" {2**45} / 2^78",
        ):
            with self.assertRaises(ArithmeticError):
                run.check_second(bad, leaves)


def basis_change():
    u = np.array([[1, -1j], [1, 1j]]) / np.sqrt(2)
    U = kron(u, u, u)

    def column(label):
        ops = [
            (X if label & (8 * bit) else I) @ (Z if label & bit else I)
            for bit in (4, 2, 1)
        ]
        W = U @ kron(*ops).T @ U.conj().T
        return (W - W[0, 0] * np.eye(8)).ravel()[1:]

    return np.stack([column(i) for i in range(1, 64)], axis=1)


class MatrixChecks(unittest.TestCase):
    def test_all_initial_polarizations(self):
        # Export the actual lower triangles from the primary implementation.
        # Each batch contains ten unordered vertex pairs for one angular node.
        R = basis_change()
        unit = np.eye(8).ravel()[1:]
        projection = np.eye(63) - np.outer(unit, unit) / 8
        self.assertLess(
            np.max(abs(R.conj().T @ projection @ R - 8 * np.eye(63))), 1e-12
        )

        def fill(m):
            return m + np.tril(m, -1).conj().transpose(0, 2, 1)

        with tempfile.TemporaryDirectory() as name:
            path = Path(name)
            run.build(run.ROOT / "tests" / "matrices.cpp", path / "matrices")
            with subprocess.Popen(
                [path / "matrices"], stdout=subprocess.PIPE
            ) as runner:
                with runner.stdout as pipe:
                    count = 0
                    for data in stream():
                        v = np.frombuffer(data, dtype=np.int64).reshape(10, 2016, 2)
                        W = np.zeros((10, 63, 63), complex)
                        W[(slice(None), *np.tril_indices(63))] = (
                            v[:, :, 0] + 1j * v[:, :, 1]
                        ) / 2**48
                        target = R.conj().T @ fill(W) @ R
                        a = np.frombuffer(pipe.read(10 * 63 * 63 * 16), dtype=np.int64)
                        a = a.reshape(10, 63, 63, 2)
                        result = fill((a[:, :, :, 0] + 1j * a[:, :, :, 1]) / 2**40)
                        self.assertLess(np.max(abs(target - result)), 2e-10)
                        count += 10
                    self.assertEqual(count, 1800)
                    self.assertEqual(pipe.read(1), b"")
                self.assertEqual(runner.wait(), 0)

    def test_malformed_streams_and_primary_negative_controls(self):
        with tempfile.TemporaryDirectory() as name:
            path = Path(name)
            run.build(run.AUDIT / "cover.cpp", path / "cover")
            subprocess.run(
                [path / "cover", "--self-test"], check=True, capture_output=True
            )
            run.build(run.ALT / "triangular.cpp", path / "triangular")
            for data in (b"", b"short", bytes(40320 * 8)):
                proc = subprocess.run(
                    [path / "triangular"], input=data, capture_output=True
                )
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn(b"certificate failed", proc.stderr)


if __name__ == "__main__":
    unittest.main()
