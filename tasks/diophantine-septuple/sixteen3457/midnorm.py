"""Find explicit intermediate norms in the quadratic base fields of all seven charts."""

from sage.all import (
    ZZ,
    GF,
    matrix,
    prod,
    pari,
    diagonal_matrix,
    hilbert_symbol,
    kronecker_symbol,
    gcd,
)
from localpoints import d, e
from pairing import small

T = GF(2)
ram = set(d.prime_divisors() + e.prime_divisors())
base = [ZZ(-1)] + sorted(set(small) | ram)


def bits(t, P):
    return [int(t < 0)] + [int(t.valuation(p) % 2) for p in P[1:]]


def normbs(k, P):
    # All Q square classes supported on P which are quadratic norms from K.
    # Include the diagonal rational classes when lifting this basis.
    out = [(p, ZZ(0), ZZ(1), p) for p in P]
    A = []
    for p in P:
        if p > 2 and k % p:
            if kronecker_symbol(k, p) < 0:
                A.append([int(q == p) for q in P])
        else:
            A.append([int(hilbert_symbol(q, k, p) == -1) for q in P])
    for h in matrix(T, A).right_kernel().basis_matrix():
        t = ZZ(prod(q for q, r in zip(P, h) if r))
        F = matrix(
            ZZ, [[p, (k * t).valuation(p)] for p in P[1:] if not k % p or not t % p]
        )
        assert prod(p**a for p, a in F) == abs(k * t)
        x, y, z = map(ZZ, pari.qfsolve([diagonal_matrix(ZZ, [1, -k, -t]), F]))
        assert x * x - k * y * y == t * z * z
        assert z and gcd([x, y, z]) == 1
        out.append((x, y, t, z))
    return out


def localbits(x, y, r, p):
    t = x + y * r
    if p < 0:
        assert not t.contains_zero()
        return int(t < 0), 0
    assert t and t.precision_relative() > 6
    return int(t.valuation() % 2), int(not t.unit_part().is_square())


def multiply(k, L):
    X = ZZ(1)
    Y = ZZ(0)
    for x, y, t, z in L:
        X, Y = X * x + k * Y * y, X * y + Y * x
    g = gcd(X, Y)
    if g > 1 and g.is_square():
        X //= g
        Y //= g
    return X, Y
