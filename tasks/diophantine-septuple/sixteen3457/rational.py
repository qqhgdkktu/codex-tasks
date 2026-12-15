"""Generate rational norm factors representing the epsilon-1 twist and other known shifts."""

from sage.all import (
    ZZ,
    QQ,
    GF,
    vector,
    matrix,
    prod,
    pari,
    diagonal_matrix,
    hilbert_symbol,
    kronecker_symbol,
    gcd,
)
from localpoints import S, W, basis
from functions import prodm
import json
from functools import lru_cache

T = GF(2)
P = [ZZ(-1)] + S


def signed(q):
    h = prod(p for p in P[1:] if q.valuation(p) % 2) * (-1 if q < 0 else 1)
    assert (QQ(q) / h).is_square()
    return ZZ(h)


def row(M):
    q = [
        signed(prod(ZZ(v["coords"][i]) for j, v in enumerate(basis) if M >> j & 1))
        for i in range(4)
    ]
    return q + [prod(q)]


def bits(t):
    return [int(t < 0)] + [int(t.valuation(p) % 2) for p in S]


def hs(x, y, p):
    return int(hilbert_symbol(x, y, p) == -1)


def conic(d, c):
    if c == 1:
        return (QQ(1), QQ(0))
    M = diagonal_matrix(ZZ, [1, -d, -c])
    F = matrix(ZZ, [[p, (d * c).valuation(p)] for p in S if not d % p or not c % p])
    assert prod(p**a for p, a in F) == abs(d * c)
    x, y, z = map(ZZ, pari.qfsolve([M, F]))
    assert x * x - d * y * y == c * z * z
    assert z and gcd([x, y, z]) == 1
    return QQ(x) / z, QQ(y) / z


@lru_cache(None)
def system(i):
    js = [j for j in range(5) if i != j]
    ds = [W[i] - W[j] for j in js]
    D = [signed(prodm(ds, m)) for m in range(1, 16)]
    cnt = len(P)
    M = []
    for a, d in enumerate(D):
        for p in P:
            # At an odd prime outside d only its own valuation can contribute.
            if p > 2 and d % p:
                h = [int(q == p and kronecker_symbol(d, p) < 0) for q in P]
            else:
                h = [hs(q, d, p) for q in P]
            if any(h):
                M.append([0] * (cnt * a) + h + [0] * (cnt * (14 - a)))
    for j in range(4):
        for b in range(cnt):
            row0 = [0] * (cnt * 15)
            for m in range(1, 16):
                if m >> j & 1:
                    row0[(m - 1) * cnt + b] = 1
            M.append(row0)
    return matrix(T, M), D, js


def solve(i, MASK):
    A, D, js = system(i)
    delta = row(MASK)
    targets = [delta[i] * delta[j] for j in js]
    rhs = vector(T, [0] * (A.nrows() - len(P) * 4) + sum(map(bits, targets), []))
    r = A.solve_right(rhs)
    assert A * r == rhs
    z = []
    for j, d in enumerate(D):
        c = ZZ(prod(q for m, q in enumerate(P) if r[j * len(P) + m]))
        if c == 1:
            continue
        x, y = conic(d, c)
        z.append([j + 1, str(x), str(y), str(d), str(c)])
    scales = []
    for j, t in enumerate(targets):
        L = prod(ZZ(c) for m, x, y, d, c in z if m >> j & 1)
        s = (QQ(t) / L).sqrt()
        assert s * s * L == t
        scales.append(str(s))
    print(
        "twist",
        MASK,
        "i",
        i,
        "matrix",
        A.nrows(),
        A.ncols(),
        A.rank(),
        "factors",
        len(z),
        flush=True,
    )
    return dict(factors=z, scales=scales)


if __name__ == "__main__":
    pari.allocatemem(128000000)
    json.dump([solve(i, 32) for i in range(4)], open("rational.json", "w"))
