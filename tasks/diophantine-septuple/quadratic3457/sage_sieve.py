"""SageMath verification with group operations over the residue fields."""

if not __debug__:
    raise RuntimeError("Enable assertions.")
import csv
import json
import sys
from pathlib import Path

from sage.all import GF, QQ, ZZ, EllipticCurve, PolynomialRing, prod

src = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent
idx = 5 if (src / "S3457.csv").is_file() else int(src.name[1:])
assert idx in (3, 5, 7, 9, 11)
with (src / ("S3457.csv" if idx == 5 else f"V{idx}.csv")).open() as fo:
    T = list(map(QQ, next(csv.reader(fo))[1].split()))
packet = json.loads((src / "packet.json").read_text())
W = list(map(ZZ, packet["roots"]))
p = 101 if idx == 7 else 83
S = (W[3] - W[4]) / (1 / T[4] - 1 / T[3])
U = W[3] + S / T[3]
L = (S**5 / prod(T[:5])).sqrt()
assert all(U - S / t == a for t, a in zip(T, W))
assert all((1 + t * u).is_square() for t in T for u in T if t != u)
X = PolynomialRing(QQ, "x").gen()
f = prod(X - z for z in W)
a, b, c = f[4], f[3], f[2]
assert f(U) == L * L
u1 = U + T[-1] * S
v1 = f(u1).sqrt()
E = EllipticCurve([0, 601, 0, -4469256, 2857971600])
from functools import cache
from itertools import combinations, product

P = E(0, 53460)
H = E(1296, 15876)
outer = [(idx * P + j * H)[0] for j in range(3)]
assert all(
    T[i] * 1485 == z for i, z in zip([0, 3, 5] if idx == 5 else [0, 5, 3], outer)
)


@cache
def prime_data(l):
    l = ZZ(l)
    assert l.is_prime() and l >= 13
    G = E.change_ring(GF(l))
    A = G(P)
    B = G(H)
    return G, A, B, [idx * A + j * B for j in range(3)]


def test(U, Q):
    def line_x(R):
        # The identity (0:1:0) of the cubic maps to (1:0) on the x-line.
        return R[0] if R[2] else R[1]

    return all(
        (line_x(z) * line_x(U) + ZZ(1485) ** 2 * z[2] * U[2]).is_square() for z in Q
    )


seeds = (
    [937 if idx == 11 else 211]
    if idx in (3, 9, 11)
    else [13, 17, 19, 23, 73, 103, 199, 211, 337]
)
for l in seeds:
    G, A, B, Q = prime_data(l)
    assert (12 * A).is_zero() and (3 * B).is_zero()
pairs = list(product(range(1, 12, 2), range(3)))
for l in seeds:
    G, A, B, Q = prime_data(l)
    pairs = [(i, j) for i, j in pairs if test(i * A + j * B, Q)]
assert pairs == [(1, 0), (11, 0)]
M = ZZ(12)
count = 0
for index, row in sorted(packet["sieve"].items(), key=lambda z: int(z[0])):
    q, n, *seq = map(ZZ, row)
    left = set(range(q))
    assert q.is_prime() and len(seq) == 2 * n
    for l, r in zip(seq[::2], seq[1::2]):
        G, A, B, Q = prime_data(l)
        assert (r * A).is_zero() and r.divides(q * M)
        count += 1
        left = {k for k in left if test(((1 + k * M) % r) * A, Q)}
    assert left == {0}
    M *= q
print("Seed", pairs, "tests", count, "modulus", M, flush=True)
dics = ZZ(f.discriminant() * 2**8)
places = sorted(ZZ(x) for x in packet["selmer"] if x != "0")
assert all(q.is_prime() and dics % q == 0 for q in places)
assert prod(q ** dics.valuation(q) for q in places) == dics and p not in places
sm = nodes = eq = 0
for l in sorted(places + [ZZ(p)]):
    if idx != 5 and l > 13 and S.valuation(l) == 0:
        pts = [(i, j) for i, j in combinations(range(5), 2) if W[i] % l == W[j] % l]
        if len(pts) == 1:
            i, j = pts[0]
            if (
                T[i].valuation(l) == T[j].valuation(l) == 0
                and (T[i] - T[j]).valuation(l) == 1
            ):
                assert (U - W[i]).valuation(l) == 0
                nodes += 1
                continue
    if idx == 5 and l > 130468:
        assert all(t.valuation(l) == 0 for t in (L, S, *T[:5]))
        pts = [(i, j) for i, j in combinations(range(5), 2) if W[i] % l == W[j] % l]
        assert len(pts) == 1
        i, j = pts[0]
        assert (T[i] - T[j]).valuation(l) == 1
        assert any(not GF(l)(1 - t / T[i]).is_square() for t in T[:5])
        nodes += 1
        print("Collision is impossible", l, i, j)
        continue
    sm += 1
    if l < 13:
        r = {2: 3, 3: 12, 5: 2, 7: 6, 11: 4}[l]
        R = r * P
        d = (-R[0] / R[1]).valuation(l)
        assert d > 0 and R[0].valuation(l) == -2 * d and R[1].valuation(l) == -3 * d
    else:
        r = packet["periods"][str(l)]
        assert (r * prime_data(l)[1]).is_zero()
        d = 1
    assert M % r == 0
    depth = d + (M / r).valuation(l)
    bound = min(
        ZZ(4469256).valuation(l) + 2 * depth,
        ZZ(5715943200).valuation(l) + 4 * depth,
        ZZ(106920).valuation(l) + depth,
    ) - ZZ(1485).valuation(l)
    assert bound >= 1 and bound + min(t.valuation(l) for t in T[:5]) > 2 * ZZ(
        2
    ).valuation(l)
    gap = S.valuation(l) + bound - (2 * L).valuation(l)
    assert gap >= 0
    if gap == 0:
        assert (
            idx in (7, 9, 11) and l > 13 and S.valuation(l) == 1 and L.valuation(l) == 2
        )
        assert sum((w - U).valuation(l) > 0 for w in W) == 4
        eq += 1
    if l == p:
        print(p, "depth", depth, bound)
        assert bound >= 2
print("Prime counts: strict, boundary, simple", sm - eq, eq, nodes)
assert (sm - eq, eq, nodes, count, len(packet["sieve"])) == {
    3: (11, 0, 17, 22, 18),
    5: (52, 0, 5, 110, 49),
    7: (7, 23, 57, 30, 15),
    9: (8, 30, 69, 15, 14),
    11: (8, 42, 73, 15, 14),
}[idx]
