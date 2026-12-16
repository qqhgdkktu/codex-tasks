"""Optional construction of the 20 weights with PARI conics and binary elimination.
Run with Sage Python. No output file is changed. The independent targets.py
verifier checks the supplied integers without needing the same PARI choices.
"""

from pathlib import Path
import json, math
from math import prod
from sage.all import ZZ, pari, matrix, diagonal_matrix, prime_range, QQ, Qp
from gmpy2 import legendre

root = Path(__file__).resolve().parents[1]
R = json.load(open(root / "unbounded/genus2/certificates/fast_cert.json"))
S = sorted(R["selmer"]["support"])
D = {
    int(i): int(row["d"])
    for i, row in json.load(open(root / "fibres3457/points.json")).items()
}
df = {i: [int(p) for p in ZZ(d).prime_divisors()] for i, d in D.items()}
C = [[int(x) for x in v["coords"][:4]] for v in R["selmer"]["basis"]]


def solve(rows, want):
    piv = {}
    for i, x in enumerate(rows):
        c = 1 << i
        while x:
            j = x.bit_length()
            if j not in piv:
                piv[j] = (x, c)
                break
            a, b = piv[j]
            x ^= a
            c ^= b
    u = 0
    while want:
        j = want.bit_length()
        if j not in piv:
            raise ValueError(("rank failure", len(piv), j))
        a, b = piv[j]
        u ^= b
        want ^= a
    return u, len(piv)


def sym(n, p):
    v = 0
    while n % p == 0:
        n //= p
        v ^= 1
    if p == 2:
        return 4 * v + {1: 0, 3: 3, 5: 2, 7: 1}[n % 8]
    return v * 2 + int(legendre(n, p) < 0)


def full(p):
    return (
        p != 2
        and solve(
            [sum(sym(x, p) << (2 * i) for i, x in enumerate(c)) for c in C[:5]], 0
        )[1]
        == 4
    )


def sqfree(x, S):
    z = -1 if x < 0 else 1
    x = abs(x)
    for p in S:
        while x % p == 0:
            x //= p
            z = z // p if z % p == 0 else z * p
    assert x == 1
    return z


def target(m):
    return [
        sqfree(
            prod(
                x
                for r, row in enumerate(C)
                if m >> r & 1
                for j, x in enumerate(row)
                if j != i
            ),
            S,
        )
        for i in range(4)
    ]


good = [p for p in S if full(p)]
slot = {}
for row in (root / "fibres3457/test.log").read_text().splitlines():
    if row.startswith("Split "):
        _, p, _, i, _, _, s, _, _ = row.split()
        slot[int(p)] = (int(i), int(s))
slot[137] = slot[106207] = (0, 1)
for p in good:
    slot[p] = (next(i for i in D if sym(D[i], p) == 0), 0)
assert len(slot) == len(S) and all(sym(D[i], p) == 0 for p, (i, s) in slot.items())
P = [int(p) for p in prime_range(3, 17000) if int(p) not in S and full(int(p))]
aux = {i: [p for p in P if legendre(D[i], p) == 1] for i in D}
keys = list(D)


def masks():
    # one variable per base and good auxiliary, with even total exponent.
    cond = {
        i: [p for p in S if slot[p][0] != i] + [p for p in df[i] if p not in S]
        for i in D
    }

    def vec(i, x):
        return sum(
            sym(x, p) << (3 * j + 300 * keys.index(i)) for j, p in enumerate(cond[i])
        )

    A = []
    for p in P:
        k = [i for i in D if p in aux[i]]
        if not k:
            continue
        for j in k[1:]:
            A.append((p, k[0], j, vec(k[0], p) ^ vec(j, p)))
    for i in keys[1:]:
        A.append((-1, 0, i, vec(0, -1) ^ vec(i, -1)))

    def equation(z):
        n = {i: prod(p for p in S if z % p == 0 and slot[p][0] == i) for i in D}
        if z < 0:
            n[0] *= -1
        rhs = sum(vec(i, x) for i, x in n.items())
        sol, r = solve([x[3] for x in A], rhs)
        for t, (p, i, j, _) in enumerate(A):
            if sol >> t & 1:
                for k in (i, j):
                    n[k] = n[k] // p if p > 0 and n[k] % p == 0 else n[k] * p
        assert all(vec(i, x) == 0 for i, x in n.items())
        assert QQ(prod(n.values()) / ZZ(z)).is_square()
        return n

    return equation


def lift(i, c):
    d = D[i]
    pset = [p for p in S + aux[i] if c % p == 0]
    assert prod(pset) == abs(c)
    f = set(df[i])
    assert not f.intersection(pset)
    fac = matrix(ZZ, [[p, 1] for p in sorted(f | set(pset))])
    x, y, z = map(int, pari.qfsolve([diagonal_matrix(ZZ, [1, -d, -c]), fac]))
    assert x * x - d * y * y == c * z * z and z and math.gcd(x, y, z) == 1
    return x, y, z


def local(i, c, x, y, z, p):
    d = D[i]
    if p in good and sym(d, p) == 0:
        return 0, True
    F = Qp(p, 300)
    a = F(d)
    if a.is_square():
        if slot[p][0] == i:
            t = slot[p][1]
            assert t
        else:
            t = 1
        g = x + y * t * a.sqrt()
    else:
        assert F(c).is_square()
        h = z * F(c).sqrt()
        g = 2 * (x + h)
        if not g:
            g = 2 * (x - h)
    assert g and g.precision_relative() > 20
    return sym(int(g.unit_part().residue(4 if p == 2 else 1)), p) + (
        4 if p == 2 else 2
    ) * (int(g.valuation()) % 2), False


def fix(i, c, x, y, z):
    cols = []

    def packq(q):
        return sum(sym(q, p) << (3 * j) for j, p in enumerate(S))

    rhs = 0
    for j, p in enumerate(S):
        val, free = local(i, c, x, y, z, p)
        rhs |= val << (3 * j)
        if free:
            cols.extend((1 << (3 * j + k), 1) for k in range(2))
        elif sym(D[i], p):
            cols.append((sym(D[i], p) << (3 * j), 1))
    cols.extend((packq(q), q) for q in [-1] + S + aux[i])
    u, r = solve([v for v, q in cols], rhs)
    q = prod(q for j, (v, q) in enumerate(cols) if u >> j & 1)
    for p in S:
        a, free = local(i, c, x, y, z, p)
        if not free:
            assert a ^ sym(q, p) in [0, sym(D[i], p)]
    return q


if __name__ == "__main__":
    build = masks()
    pari.allocatemem(128000000, silent=True)
    records = {}
    for j, beta in enumerate(target(32)):
        for i, c in build(beta).items():
            x, y, z = lift(i, c)
            q = fix(i, c, x, y, z)
            records[f"{j}-{i}"] = [c, x, y, z, q]
    print(json.dumps(records, indent=2))
