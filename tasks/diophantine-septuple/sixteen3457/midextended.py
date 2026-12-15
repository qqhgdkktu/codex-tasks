"""Lifting with auxiliary split and inert variables."""

from marks import CHARTS
from midnorm import T, base, bits, d, e, localbits, multiply, normbs
from sage.all import (
    ZZ,
    pari,
    matrix,
    diagonal_matrix,
    prod,
    gcd,
    kronecker_symbol,
    hilbert_symbol,
    Qp,
    RealIntervalField,
)
from localpoints import dual, alpha_at
from rational import row
import sys, json


def choose_q(k):
    R = [ZZ(2)] + [p for p in k.prime_divisors() if p != 2]

    def label(t):
        return sum(1 << j for j, p in enumerate(R) if hilbert_symbol(t, k, p) == -1)

    reps = {0: ZZ(1)}
    for q in base:
        if q > 0 and kronecker_symbol(k, q) < 0:
            continue
        for a, b in list(reps.items()):
            v = label(q) ^ a
            if v not in reps or abs(q * b) < abs(reps[v]):
                reps[v] = b * q
    return lambda p: reps[label(p)]


def extra_basis(k, p, q):
    c = p * q
    M = diagonal_matrix(ZZ, [1, -k, -c])
    F = matrix(
        ZZ,
        [
            [r, (k * c).valuation(r)]
            for r in sorted(set(k.prime_divisors() + q.prime_divisors() + [p]))
        ],
    )
    assert prod(r**h for r, h in F) == abs(k * c)
    x, y, z = map(ZZ, pari.qfsolve([M, F]))
    assert x * x - k * y * y == c * z * z
    assert z and gcd([x, y, z]) == 1
    return x, y, c, z


def extension(P, raw):
    E = {}
    for l, k in enumerate([d, e]):
        q = choose_q(k)
        std = normbs(k, base)
        std.extend((ZZ(p), ZZ(0), ZZ(1), ZZ(p)) for p in raw["inert"][l])
        fields = [m for i, m in CHARTS if i == l]
        for m in fields:
            E[m] = std[:]
        for pp, vs in raw["split"]:
            p = ZZ(pp)
            if p not in P:
                continue
            choices = [(m, r) for i, m, r in vs if i == l]
            if choices:
                x, y, c, z = extra_basis(k, p, q(p))
                assert x % p or y % p
                for m, r in choices:
                    h = 1 if (x + y * r) % p == 0 else p
                    E[m].append((h * x, h * y, c, h * z))
        print("classes", l, [len(E[m]) for m in fields], flush=True)
    return E


def kernel(l, m, bs, P):
    k = (d, e)[l]
    delta = row(m)
    eqs = []
    for p in base:
        if p == 2:
            continue
        if p < 0:
            K = F = RealIntervalField(2000)
            r = K(k).sqrt()
        else:
            F = Qp(p, 55)
            K, r = dual(p, F, k)
        for t in [r, -r] if K == F else [r]:
            al = alpha_at(l, t)
            h = 1 if p < 0 else int(K.residue_field().order() % 4 == 3)
            rows = [localbits(al[i] * delta[i], 0, t, p) for i in range(4)]
            if not any(a or b for a, b in rows):
                continue
            cols = [localbits(x, y, t, p) for x, y, a, z in bs]
            for a, b in set(rows):
                if not a and not b:
                    continue
                u = [(x * (a * h + b) + a * y) % 2 for x, y in cols]
                if any(u):
                    eqs.append(u)
    A = matrix(T, eqs).right_kernel().basis_matrix()
    # Sparse valuation record
    norms = matrix(T, len(bs), len(P), sparse=False)
    for i, (x, y, c, z) in enumerate(bs):
        norms[i, 0] = int(c < 0)
        if abs(c) != 1:
            for j, p in enumerate(P[1:], 1):
                if c % p == 0:
                    while c % p == 0:
                        c //= p
                        norms[i, j] += 1
                    if abs(c) == 1:
                        break
            assert abs(c) == 1
    B = A * norms
    print("basis", l, m, len(eqs), len(bs), A.nrows(), B.rank(), flush=True)
    return A, B


def run_extended(limit):
    raw = json.load(open("primes.json"))
    P = base + [ZZ(p) for p, r in raw["split"][:limit]]
    bs = extension(P, raw)
    agg = {m: kernel(l, m, bs[m], P) for l, m in CHARTS}
    target = matrix(T, [bits(t, P) for t in row(112)[:4]])
    A = matrix(T, [z for l, m in CHARTS for z in agg[m][1].rows()])
    print("product", A.nrows(), A.ncols(), A.rank(), A.stack(target).rank(), flush=True)
    assert A.rank() == A.stack(target).rank()
    s = A.solve_left(target)
    assert s * A == target
    res = []
    off = 0
    for l, m in CHARTS:
        A, B = agg[m]
        vals = s[:, off : off + A.nrows()] * A
        off += A.nrows()
        source = bs[m]
        items = []
        for i, v in enumerate(vals):
            picked = [w for w, t in zip(source, v) if t]
            x, y = multiply((d, e)[l], picked)
            items.append(
                dict(x=str(x), y=str(y), terms=[list(map(str, g)) for g in picked])
            )
        print(
            "witness",
            l,
            m,
            [(len(g["terms"]), ZZ(g["x"]).nbits()) for g in items],
            flush=True,
        )
        res.append(dict(l=l, m=m, items=items))
    json.dump(dict(P=list(map(int, P)), charts=res), open("midnorm.json", "w"))


if __name__ == "__main__":
    pari.allocatemem(128000000)
    run_extended(int(sys.argv[1]) if len(sys.argv) > 1 else 650)
