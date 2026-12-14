"""Numerical cross-check using 64 Kraus operators in the original basis.

The negative control reverses the sign of the imaginary contribution.
This optional test uses NumPy and plays no role in the certificate.
"""

from itertools import product

import numpy as np

from basis import V, den, qa, tensors

rng = np.random.default_rng(855154)
pauli = [
    np.eye(2),
    np.array([[0, 1], [1, 0]]),
    np.array([[0, -1j], [1j, 0]]),
    np.diag([1, -1]),
]
q = float(qa)
weights = [1 - q, q / 3, q / 3, q / 3]
ops = np.array(
    [
        np.sqrt(weights[i] * weights[j] * weights[k])
        * np.kron(np.kron(pauli[i], pauli[j]), pauli[k])
        for i, j, k in product(range(4), repeat=3)
    ]
)


def T(B):
    return (ops @ B @ ops).sum(axis=0)


U = np.array([[1, -1j], [1, 1j]]) / np.sqrt(2)
U = np.kron(np.kron(U, U), U)
rows = np.tril_indices(63)
raw = np.array(
    [[c0 / den, cy / den, cz / den, cx / den] for a, b, c0, cy, cz, cx in tensors()]
).reshape(10, 2016, 4)


def moments(W, u):
    Y = T(W)
    return (
        u.conj() @ (T(W @ W.conj().T + W.conj().T @ W) - 2 * Y.conj().T @ Y) @ u
    ).real


def compare():
    v = rng.dirichlet(np.ones(4))
    x = np.zeros(8)
    x[[1, 2, 4, 7]] = v @ V / 6
    alpha, beta = rng.normal(size=2) + 1j * rng.normal(size=2)
    alpha, beta = np.array([alpha, beta]) / np.linalg.norm([alpha, beta])
    u = alpha * x + beta * x[::-1]
    y = 2 * np.imag(alpha.conjugate() * beta)
    z = abs(alpha) ** 2 - abs(beta) ** 2
    r = 2 * np.real(alpha.conjugate() * beta)
    w = rng.normal(size=63) + 1j * rng.normal(size=63)
    w /= np.linalg.norm(w)
    W = U.conj().T @ np.r_[0, w].reshape(8, 8) @ U
    actual = moments(W, u)
    vv = np.array(
        [v[i] * v[j] * (2 if i != j else 1) for i in range(4) for j in range(i, 4)]
    )
    pol = vv @ raw.reshape(10, -1)
    pol = pol.reshape(2016, 4)

    def predict(s):
        A = np.zeros((63, 63), complex)
        A[rows] = pol @ [1, y, z, s * 1j * r]
        A = A + np.tril(A, -1).conj().T
        return (w.conj() @ A @ w).real

    return abs(predict(1) - actual), abs(predict(-1) - actual)


def main():
    errors = np.array([compare() for _ in range(120)])
    maximum = errors[:, 0].max()
    controls = np.count_nonzero(errors[:, 1] > 1e-5)
    print("Maximum discrepancy", maximum, "negative controls above 1e-5", controls)
    if not (maximum < 1e-12 and controls > 100):
        raise SystemExit("Kraus cross-check failed.")


if __name__ == "__main__":
    main()
