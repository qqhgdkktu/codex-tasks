"""Cross-check homogeneous lifts and deeper formal displacements.

Unlike direct.py the mixed sequence is computed by binary splitting. An
exact integer identity checks the elliptic division-polynomial scaling.
"""

from functools import lru_cache

from corrections import entries
from data import HERE, Q, json, red
from direct import ell
from kummer import B, O, evaluate
from sieve import A, C, P
from sieve import B as b

p = 83


def eform(X, Y):
    z, x = X
    u, w = Y
    d = x * u + z * w
    q = z * u
    return (
        (x * u - z * w) ** 2,
        (x * w + b * q) * d + 2 * A * x * w * q + 2 * C * q * q,
        (x * w - b * q) ** 2 - 4 * C * q * (d + A * q),
    )


@lru_cache(None)
def psi_int(n):
    if n == 0:
        return 0
    if n == 1:
        return 1
    if n == 2:
        return 2 * P[1]
    if n == 3:
        return 4 * A * C - b * b
    if n == 4:
        return psi_int(2) * (2 * b * psi_int(3) - 16 * C * C)
    j = n // 2
    if n % 2:
        return psi_int(j + 2) * psi_int(j) ** 3 - psi_int(j - 1) * psi_int(j + 1) ** 3
    r = psi_int(j) * (
        psi_int(j + 2) * psi_int(j - 1) ** 2 - psi_int(j - 2) * psi_int(j + 1) ** 2
    )
    assert r % psi_int(2) == 0
    return r // psi_int(2)


def KE(n):
    return psi_int(n) ** 2, -psi_int(n - 1) * psi_int(n + 1)


def check_e():
    v = [(0, 1)] + [KE(n) for n in range(1, 44)]
    for n in range(1, 44):
        assert tuple(u % (p * p) for u in v[n]) == ell(n)
        U, V = v[(n + 1) // 2], v[n // 2]
        D = v[n % 2]
        X = v[n]
        r, s, t = eform(U, V)
        assert (
            r == X[0] * D[0] and 2 * s == X[0] * D[1] + X[1] * D[0] and t == X[1] * D[1]
        )
    print(
        "Exact elliptic homogeneous division-polynomial identities through n=43 verified."
    )


def higher(k):
    m = p ** (k + 1)

    def log_p(q):
        a = pow(red(q, m), p - 1, m) - 1
        assert a % p == 0
        return (
            sum(
                (-1) ** (j - 1) * a**j * pow(j * (p - 1), -1, m)
                for j in range(1, k + 1)
            )
            % m
        )

    mu = json.loads((HERE / "mu.json").read_text())
    c = {
        key: sum(red(Q(v), m) * log_p(int(q)) for q, v in vals.items()) % m
        for key, vals in mu.items()
    }
    J0, J1, Jp = (tuple(u % m for u in entries[t]) for t in ["D0", "D1", "D0+D1"])

    def dagger(u, v, d):
        j = next(j for j, t in enumerate(d) if t % p)
        inv = pow(d[j], -1, m)
        pair = u + v

        def term(i, r):
            if len(d) == 2:
                return eform(u, v)[i + r] % m
            return evaluate(B[i, r], pair) % m

        lead = term(j, j) * inv % m
        result = tuple((2 * term(i, j) - d[i] * lead) * inv % m for i in range(len(d)))
        assert all(
            (2 * term(i, r) - result[i] * d[r] - result[r] * d[i]) % m == 0
            for i in range(len(d))
            for r in range(i, len(d))
        )
        return result

    @lru_cache(None)
    def scale(u, n):
        if n == 0:
            return O if len(u) == 4 else (0, 1)
        if n == 1:
            return u
        return dagger(scale(u, n // 2), scale(u, (n + 1) // 2), scale(u, n % 2))

    @lru_cache(None)
    def shift(n):
        if n == 0:
            return J0
        if n == 1:
            return Jp
        return dagger(shift((n + 1) // 2), scale(J1, n // 2), shift(n % 2))

    n = 746 * p ** (k - 1)
    s = 42 * p ** (k - 1)

    def F(v, n, j, key):
        h = (
            log_p(scale(v, n + 1)[j])
            - log_p(v[j])
            - log_p(scale(v, n)[-1])
            - 2 * n * c[key]
        )
        return h % m

    a = F(J0, n, 1, "D0")
    h = (
        log_p(shift(n)[1])
        - log_p(J0[1])
        - log_p(scale(J1, n)[-1])
        - n * (c["D0+D1"] - c["D0"] - c["D1"])
    )
    e = F((1, 0), s, 0, "E")
    t = (a, h % m, e)
    assert t == tuple(p**k * u for u in (35, 47, 54))
    if k == 1:
        assert shift(n) == (0, 3021, 1580, 1698)
    print(
        "Formal depth",
        k,
        "normalized residues",
        tuple(u // p**k for u in t),
        "modulus",
        m,
    )


if __name__ == "__main__":
    check_e()
    for k in (1, 2, 3, 4, 5):
        higher(k)
