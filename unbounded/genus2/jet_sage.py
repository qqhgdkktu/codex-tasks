"""Independent Sage arithmetic for the S3457 test and optional jet witnesses.

    sage -python jet_sage.py S3457.csv [jets.json]

The root series is a product of binomial expansions with integral Catalan
coefficients. The auxiliary-divisor calculation for S3457 uses 52 individual
additions, separately from the translated binary chain of directions.py.
"""

import json
import sys
from fractions import Fraction as Q
from itertools import combinations
from math import prod

from directions import certificate, load, local_model
from sage.all import GF, ZZ, HyperellipticCurve, PolynomialRing, Zmod, matrix
from sage.version import version


def ring_data(T, p):
    m = p * p
    K = PolynomialRing(Zmod(m), "u")
    u = K.gen()

    def red(t):
        return t.numerator * pow(t.denominator, -1, m) % m

    b = [red(t - T[-1]) for t in T[:-1]]
    f = prod(1 + t * u for t in b)
    assert f == K(local_model(T, p))
    return K, b, f


def sage_order(f, p, n):
    F = GF(p)
    curve = HyperellipticCurve(f.change_ring(F))
    J = curve.jacobian()(F)
    D = J(curve(0, 1))
    assert n * D == J(0)
    for q in ZZ(n).prime_divisors():
        assert (n // q) * D != J(0)
    return D


def root(K, b, n):
    # binom(1/2,k)=(-1)^(k-1) Catalan(k-1) / 2^(2k-1), k>=1.
    m = int(K.base_ring().order())
    c = 1
    inv2 = pow(2, -1, m)
    scale = inv2
    coeff = [1]
    for k in range(1, n):
        coeff.append((c % m) * scale % m)
        c = c * (4 * k - 2) // (k + 1)
        scale = -scale * inv2 * inv2 % m
    v = K.one()
    for t in b:
        powers = [1]
        for _ in range(1, n):
            powers.append(powers[-1] * t % m)
        v = (v * K([z * r % m for z, r in zip(coeff, powers)])).truncate(n)
    return v


def inverse(v, n):
    K = v.parent()
    assert v[0].is_unit()
    z = K(~v[0])
    d = 1
    while d < n:
        d = min(n, 2 * d)
        z = (z * (2 - v * z)).truncate(d)
    assert (z * v).truncate(n) == 1
    return z


def translated(f, p, n):
    """Use all split nonbranch pairs with fixed abscissae in 1,...,p-1."""
    K = f.parent()
    u = K.gen()
    R = K.base_ring()
    pts = [(a, b) for a in range(1, p) for b in range(p * p) if b % p and f(a) == b * b]
    complete = 0
    directions = set()
    sample = None
    for (a, v), (b, w) in combinations(pts, 2):
        if a == b:
            continue
        U = (u - a) * (u - b)
        V = v + (u - a) * (R(w - v) / R(b - a))
        assert not (f - V * V) % U
        for _ in range(n):
            if not U(0).is_unit():
                break
            W = V + U * ((1 - V(0)) / U(0))
            q, r = (f - W**2).quo_rem(u * U)
            assert not r and q.degree() == 2 and q[2].is_unit()
            U = q * (~q[2])
            V = (-W) % U
            assert not (f - V**2) % U
        else:
            assert int(U(a)) % p == 0 and int(U(b)) % p == 0
            da = -(int(U(a)) // p) * pow(a - b, -1, p) % p
            db = -(int(U(b)) // p) * pow(b - a, -1, p) % p
            assert U(a + p * da) == U(b + p * db) == 0
            assert (int(V(a + p * da)) - v) % p == (int(V(b + p * db)) - w) % p == 0
            A = da * pow(v, -1, p)
            B = db * pow(w, -1, p)
            directions.add(((A + B) % p, (a * A + b * B) % p))
            complete += 1
            if (a, v, b, w) == (1, 280, 11, 310):
                sample = (U, V, da, db)
    print("S3457 split translations", complete, "directions", sorted(directions))
    print("S3457 sample U,V,da,db", sample)
    assert complete == 112 and sample and directions == {(1, 36)}


def single(T):
    p, n = 37, 52
    K, b, f = ring_data(T, p)
    F = GF(p)
    D = sage_order(f, p, n)
    print("S3457 f modulo 1369", f)
    print("S3457 4D 26D 52D", 4 * D, 26 * D, 52 * D)
    v = root(K, b, 2 * n)
    assert (v * v).truncate(2 * n) == f
    M = matrix(ZZ, [[ZZ(v[k - j]) for j in range(24)] for k in range(27, 52)])
    MF = M.change_ring(F)
    answer = MF[:-1].rank(), MF.rank(), M[:-1].det() % (p * p)
    print("S3457 ranks and determinant", answer)
    assert answer == (23, 23, 185)
    ker = MF.right_kernel().basis()[0]
    B = K([int(z) for z in ker])
    A = -(v * B).truncate(27)
    norm = (A * A - f * B * B).change_ring(F)
    assert norm == 26 * norm.parent().gen() ** 52
    print("S3457 kernel B", list(ker))
    print("S3457 norm", norm)
    L = A + B * v
    assert all(ZZ(L[k]) % p == 0 for k in range(n))
    low = K([ZZ(L[k]) // p for k in range(n)])
    high = K([L[n + k] for k in range(n)])
    principal = (low * inverse(v * high, n)).truncate(n)
    residue = tuple(int(principal[n - 1 - j]) % p for j in range(2))
    print("S3457 principal part direction", residue)
    n0, pair, _, _ = certificate(T, p)
    assert n0 == n and pair == residue == (1, 36)
    translated(f, p, n)


def batch(rows):
    for row in rows:
        T = tuple(map(Q, row["T"]))
        p, n = row["p"], row["n"]
        K, b, f = ring_data(T, p)
        sage_order(f, p, n)
        A, B = K(row["A"]), K(row["B"])
        assert 2 * A.degree() <= n and 2 * B.degree() + 5 <= n
        assert int(B[0]) % p and int(A[0] + B[0]) % p == 0
        norm = A * A - f * B * B
        c = int(norm[n]) % p
        assert c == row["c"] and c and all(int(norm[i]) % p == 0 for i in range(n))
        v = root(K, b, n)
        assert (v * v).truncate(n) == f.truncate(n)
        assert not (A + B * v).truncate(n).change_ring(GF(p))
        h = K([int(norm[i]) // p for i in range(n)])
        prodh = (h * inverse(v, n)).truncate(n)
        pair = tuple(int(prodh[n - 1 - j]) * pow(c, -1, p) % p for j in range(2))
        n0, test, _, _ = certificate(T, p)
        assert n == n0 and test == pair and pair[1] * c % p == row["e"] != 0
        print(row["id"], p, n, c, row["e"], *pair)
    print("Matched orders, local hypotheses and both coordinates", len(rows))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print("SageMath", version)
    (record,) = (r for r in load(sys.argv[1]) if r["id"] == "S3457")
    single(tuple(map(Q, (record.get("entries") or record["canonical_values"]).split())))
    if len(sys.argv) > 2:
        with open(sys.argv[2]) as src:
            batch(json.load(src))
