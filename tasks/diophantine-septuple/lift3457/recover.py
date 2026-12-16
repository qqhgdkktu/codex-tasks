"""Recover the affine family of comparison constants, including the eight lost bits.
Rows are F2 vectors packed with coordinate 0 in the low bit.
"""

import argparse
from collections import defaultdict, Counter
from itertools import combinations
from math import prod
from paths import DATA, OLD_DATA, load
from linear import BB, delta, groups, old, place_forms, loc, k0, pack, pp
from plan import baseval
from sage.all import Qp
from gmpy2 import legendre
import localpoints as lp

offset = {}
width = 0
for m, g in groups.items():
    offset[m] = width
    width += len(BB[g["l"]])
assert width == 2269


def parity(z):
    return z.bit_count() & 1


def indices(z):
    while z:
        j = z.bit_length() - 1
        z ^= 1 << j
        yield j


def dot(z, values):
    a = 0
    for j in indices(z):
        a ^= values[j]
    return a


def add(H, u, v=0):
    while u:
        j = u.bit_length() - 1
        if j not in H:
            H[j] = u, v
            return True
        x, y = H[j]
        u ^= x
        v ^= y
    assert not v, "Inconsistent linear observations"
    return False


def rank(rows):
    H = {}
    for x in rows:
        add(H, x)
    return len(H)


def preimage(H, u):
    v = 0
    while u:
        x, y = H[u.bit_length() - 1]
        u ^= x
        v ^= y
    return v


def affine(H, n, low=1):
    """Solve triangular equations. Free parameters start above the low RHS bits."""
    F = []
    free = 0
    for j in range(n):
        if j in H:
            x, y = H[j]
            F.append(dot(x ^ (1 << j), F) ^ y)
        else:
            F.append(1 << (low + free))
            free += 1
    return F, free


def transpose(F, n):
    return [pack((x >> i) & 1 for x in F) for i in range(n)]


def kernel(rows, n):
    H = {}
    for u in rows:
        add(H, u)
    A, d = affine(H, n)
    return transpose(A, d + 1)[1:]


def restrictions(rows):
    """Eliminate rational local values first. Track four right sides and 16 deck coefficients."""
    H = {}
    Q = defaultdict(dict)
    count = 0
    seen = set()
    for r in rows:
        p, m, b = r[:3]
        assert (p, m, b) not in seen
        seen.add((p, m, b))
        for a, q, t, v in place_forms(r):
            count += 1
            if p and p not in old:
                q &= 1
            x = (a << (20 + offset[m])) | (t << 4) | v
            assert t < 1 << 16 and v < 16
            while q:
                j = q.bit_length() - 1
                if j not in Q[p]:
                    Q[p][j] = q, x
                    break
                u, y = Q[p][j]
                q ^= u
                x ^= y
            else:
                add(H, x >> 20, x % 2**20)
    nq = sum(map(len, Q.values()))
    print(
        "Scalar equations, rational pivots, constant pivots, total rank:",
        count,
        nq,
        len(H),
        nq + len(H),
    )
    return H, Q, count


def local_class(p, x):
    if not p:
        return int(x < 0)
    a, u = pp(int(x), p)
    if p == 2:
        return int(u % 8 in (3, 7)) + 2 * (a % 2) + 4 * int(u % 8 in (3, 5))
    return 2 * (a % 2) + int(legendre(u, p) < 0)


def bits(p):
    return 1 if not p else 3 if p == 2 else 2


def vector(p, B):
    return sum(int(x) << (bits(p) * i) for i, x in enumerate(B))


def kummer(p):
    F = Qp(p, 100) if p else None
    samples = lp.reps(p, F) if p else lp.W[:4]
    B = []
    for t in samples:
        assert F(lp.fvalue(t)).is_square() if p else lp.fvalue(t) >= 0
        z = lp.pointmask(p, 0, t)[:4]
        assert all(z)
        B.append([local_class(p, x) for x in z])
    assert rank([vector(p, v) for v in B]) == (2 if not p else 6 if p == 2 else 4)
    return B


def impose(H, Q):
    # Four copies of the 112 free parameters, plus one four-bit translation at 2.
    R, d = affine(H, width, 20)
    assert d == 112

    def encoded(z, i):
        coeff = ((z >> 20) << (4 + i * d)) ^ ((z >> (4 + 4 * i)) & 15)
        return (coeff << 1) ^ ((z >> i) & 1)

    constraints = []
    for p in [0] + sorted(old):
        B = kummer(p)
        L = {}
        for q, x in Q[p].values():
            z = (x % 2**20) ^ dot(x >> 20, R)
            for i in range(4):
                u = pack(parity(q & t[i]) for t in B)
                g = encoded(z, i)
                while u:
                    j = u.bit_length() - 1
                    if j not in L:
                        L[j] = u, g
                        break
                    a, b = L[j]
                    u ^= a
                    g ^= b
                else:
                    constraints.append(g)
    L = {}
    for g in constraints:
        add(L, g >> 1, g & 1)
    F, d2 = affine(L, 4 * d + 4)
    assert (len(constraints), len(L), d2) == (294, 293, 159)
    assert rank([x >> 1 for x in F[:4]]) == 4
    print(
        "Kummer equations, rank, free parameters, deck projection:",
        len(constraints),
        len(L),
        d2,
        4,
    )
    coeff = [encoded(z, i) for i in range(4) for z in R]
    return transpose([(a & 1) ^ dot(a >> 1, F) for a in coeff], 1 + d2)


support = [-1] + sorted(old)


def rational(x):
    return sum(1 << (offset[m] + BB[g["l"]].index((x, 0))) for m, g in groups.items())


def classes():
    G = []
    for m, c in groups.items():
        b = BB[c["l"]]
        table = load(OLD_DATA / f"chi-{m}.json")
        A = []
        for p, t, _, _ in table:
            assert (t * t - k0[c["l"]]) % p == 0
            values = [int(legendre(x + y * t, p)) for x, y in b]
            assert 0 not in values
            A.append(pack(int(u < 0) for u in values))
        K = kernel(A, len(b))
        assert len(K) == 5
        G.extend(u << offset[m] for u in K)
    invisible = [x << (i * width) for x in G for i in range(4)]
    twists = [rational(x) << (i * width) for i in range(4) for x in support]
    sm = []
    for j in range(7):
        a = []
        for i in range(4):
            t = delta(1 << j, i)
            v = [int(t < 0)] + [int(t % p == 0) for p in support[1:]]
            assert prod(p for p, r in zip(support, v) if r) == t
            a += v
        sm.append(dot(pack(a), twists))
    assert rank(invisible + twists) == 448
    assert rank(invisible + sm) == 147
    return invisible, twists, sm


def quotient(M):
    G, T, V = classes()
    R = {}
    for i, x in enumerate(G + T):
        assert add(R, x, 1 << i)
    H = {}
    for x in G + V:
        assert add(H, x)
    B = []
    for x in M[1:]:
        assert x == dot(preimage(R, x), G + T)
        if add(H, x):
            z = preimage(R, x) >> len(G)
            B.append(
                [
                    prod(
                        p
                        for j, p in enumerate(support)
                        if z >> (i * len(support) + j) & 1
                    )
                    for i in range(4)
                ]
            )
    assert rank(M[1:]) == 155 and len(H) == 155 and len(B) == 8
    print("Projected kernel 155 = 140 invisible + 7 Selmer + 8 further twists.")
    # Four coordinates per mark, with generators in the order of the detection data.
    base = {}
    for m, c in groups.items():
        n = len(BB[c["l"]])
        base[str(m)] = [
            list(reversed(list(indices((M[0] >> (width * i + offset[m])) % (1 << n)))))
            for i in range(4)
        ]
    return base, B


def separate(B):
    checks = []
    places = {}
    for p in [0] + sorted(old):
        v = [vector(p, [local_class(p, x) for x in z]) for z in B]
        C = [vector(p, t) for t in kummer(p)]
        for a in kernel(C, bits(p) * 4):
            u = pack(parity(a & t) for t in v)
            if u:
                checks.append([p, a, u])
                places.setdefault(p, []).append(u)
    H = {}
    tests = [c for c in checks if add(H, c[2])]
    assert len(tests) == 8
    ranks = {p: rank(z) for p, z in places.items()}
    assert ranks[2] == 2 and all(r == 1 for p, r in ranks.items() if p != 2)
    assert len(places) == 12 and len(set(t[0] for t in tests)) == 7
    assert len({pack(parity(z & u) for p, a, u in tests) for z in range(256)}) == 256
    n = sum(
        rank([u for p, a, u in checks if p in ps]) == 8
        for ps in combinations(places, 7)
    )
    assert n == 96
    print("Local ranks", ranks)
    print("Separating triples (prime, test, response)", tests)
    print("Seven-place sets of full rank:", n)
    return tests


def recover():
    first = load(OLD_DATA / "contributions.json")
    extra = load(DATA / "extra.json")
    assert len(first) == 2258 and len(extra) == 1531
    H, Q, n = restrictions(first + extra[:191])
    assert (n, len(H), sum(map(len, Q.values()))) == (3142, 2157, 348)
    M = impose(H, Q)
    base, B = quotient(M)
    tests = separate(B)
    # A separate set of primes with independent points, with the pivot order reversed.
    A, C, n = restrictions(list(reversed(first + extra)))
    assert (n, len(A), sum(map(len, C.values()))) == (5822, 2157, 420)
    N = impose(A, C)
    assert rank(M[1:] + N[1:] + [M[0] ^ N[0]]) == 155
    result = dict(generators=base, twists=[[str(t) for t in z] for z in B], tests=tests)
    out = DATA / "candidates.json"
    assert result == load(out)
    # The former lost-unit convention must be detected even though the old ledger was consistent.
    for r in first + extra:
        if r[-1] and r[-1][0] > 1:
            r[7] = [0] * 4
    try:
        restrictions(first + extra)
    except AssertionError as e:
        assert str(e) == "Inconsistent linear observations"
        print("Rejected the lost-unit convention.")
    else:
        raise AssertionError("Corruption accepted")
    return result


if __name__ == "__main__":
    recover()
