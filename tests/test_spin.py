"""Numerical cross-check of the exact spin map in notes/finite.md.

Optional dependency: NumPy (tested with 2.3.5). Uses dense qubit matrices
for one through six sites. This does not certify large-block error bounds.
"""
import unittest
from math import comb, sqrt

try:
    import numpy as np
except ImportError:
    np = None


def direct_output(psi, weights, sites, t):
    """Apply t X + (1-t) tr(X) I/2 to each site, keeping a reference."""
    dim = 2 ** sites
    vec = np.array([[row[k] / sqrt(comb(sites, k)) for k in weights]
                    for row in psi]).ravel()
    state = np.outer(vec, vec.conj())
    for pos in range(sites):
        right = 2 ** pos
        left = dim // right  # includes the reference qubit
        view = state.reshape(left, 2, right, left, 2, right)
        reduced = np.einsum("aibcid->abcd", view)
        mixed = np.einsum("abcd,ij->aibcjd", reduced, np.eye(2) / 2)
        state = t * state + (1 - t) * mixed.reshape(state.shape)
    return state


def spin_projections(weights, sites, k):
    """Build every copy of spin s/2 directly using angular momentum."""
    s = sites - 2 * k
    dim = len(weights)
    lowering = np.array([[float((i ^ j).bit_count() == 1 and
                               weights[i] == weights[j] + 1)
                          for j in range(dim)] for i in range(dim)])
    # Highest weights at excitation k are the kernel of the raising map.
    indices = np.flatnonzero(weights == k)
    _, singular, vh = np.linalg.svd(lowering.T[:, indices], full_matrices=False)
    kernel = vh[singular < 1e-12]
    top = np.zeros((dim, len(kernel)))
    top[indices, :] = kernel.T
    levels = [top]
    for j in range(s):
        levels.append(lowering @ levels[-1] / sqrt((j + 1) * (s - j)))
    return [np.kron(np.eye(2), np.stack([level[:, i] for level in levels]))
            for i in range(len(kernel))]


def spin_formula(psi, sites, k, t):
    """Evaluate the two binomial weights and H,J from the finite note."""
    s = sites - 2 * k
    lam, r = (1 + t) / 2, (1 - t) / (1 + t)
    base = comb(sites, k) * (1 - lam) ** k * lam ** (sites - k)
    base *= (s + 1) / (sites - k + 1)
    out = np.zeros((2 * (s + 1),) * 2, dtype=complex)
    for ell in range(s + 1):
        kept = s - ell
        weight = base * comb(s, ell) * r ** ell * (1 - r) ** kept
        for b in range(sites - kept + 1):
            for v in range(ell + 1):
                vec = np.zeros((2, s + 1), dtype=complex)
                for u in range(kept + 1):
                    h = comb(kept, u) * comb(sites - kept, b) / comb(sites, u + b)
                    j = comb(kept, u) * comb(ell, v) / comb(s, u + v)
                    vec[:, u + v] = psi[:, u + b] * sqrt(h * j)
                out += weight * np.outer(vec, vec.conj())
    return out


@unittest.skipIf(np is None, "optional spin check requires NumPy")
class SpinTests(unittest.TestCase):
    def test_reference_and_every_spin(self):
        rng = np.random.default_rng(42)
        for sites in range(1, 7):
            weights = np.array([i.bit_count() for i in range(2 ** sites)])
            blocks = [spin_projections(weights, sites, k)
                      for k in range(sites // 2 + 1)]
            for t in (108329999 / 150000000, 0.15, 0.98):
                shape = (2, sites + 1)
                psi = rng.normal(size=shape) + 1j * rng.normal(size=shape)
                psi /= np.linalg.norm(psi)
                state = direct_output(psi, weights, sites, t)
                mass = 0
                for k, copies in enumerate(blocks):
                    with self.subTest(sites=sites, t=t, k=k):
                        actual = sum(p @ state @ p.T for p in copies)
                        expected = spin_formula(psi, sites, k, t)
                        np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-13)
                        mass += np.trace(actual)
                self.assertAlmostEqual(abs(mass - 1), 0.0, delta=1e-13)


if __name__ == "__main__":
    unittest.main()
