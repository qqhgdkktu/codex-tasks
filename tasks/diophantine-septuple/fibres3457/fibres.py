"""Check the five quadratic divisors, gluing ranks, and local division tests.

Usage with Sage Python: python3 -B fibres.py /path/to/diophantine-septuple
No repository files are changed. The 2-, 4- and 8-descent results are inputs.
"""

from pathlib import Path
from math import gcd, prod
import json
import os
import shutil
import sys
import tempfile

if not __debug__:
    raise SystemExit("Assertions required.")
ROOT = (
    Path(sys.argv[1]).resolve()
    if len(sys.argv) > 1
    else Path(__file__).resolve().parents[1]
)
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "lift3457"))
from paths import ROOT as imported_root

assert ROOT == imported_root
from sage.all import QQ, ZZ, PolynomialRing, prime_range
from gmpy2 import legendre

read = lambda p: json.loads(p.read_text())
cert = read(ROOT / "unbounded/genus2/certificates/fast_cert.json")
coord = [[int(z) for z in v["coords"][:4]] for v in cert["selmer"]["basis"]]
assert [v["label"] for v in cert["selmer"]["basis"]] == [
    "T1",
    "T2",
    "T3",
    "T4",
    "D0",
    "eps_1",
    "eps_2",
]
W = list(map(ZZ, cert["curve"]["quintic_roots"]))
points = {
    int(i): (int(v["d"]), tuple(map(QQ, v["R"])))
    for i, v in read(HERE / "points.json").items()
}
assert set(points) == {0, 9, 13, 16, 25}
support = cert["selmer"]["support"]
assert len(support) == len(set(support)) == 72 and 2 in support


def inds(n):
    return [i for i in range(n.bit_length()) if n >> i & 1]


def xor(v):
    a = 0
    for z in v:
        a ^= z
    return a


def rank(v):
    d = {}
    for z in v:
        while z:
            k = z.bit_length()
            if k not in d:
                d[k] = z
                break
            z ^= d[k]
    return len(d)


def roots_and_ranks():
    x = PolynomialRing(QQ, "x").gen()
    f = prod(x - w for w in W)
    rad = []
    for i, (d, (b, c, u, v)) in points.items():
        assert d > 0 and not QQ(d).is_square()
        rad.append(d)
        U = x * x - b * x + c
        assert b * b != 4 * c and (f - d * (u * x + v) ** 2) % U == 0
        for w, z in zip(W[:4], coord[6]):
            a = U(w) / z
            assert a and (a.is_square() or (a / d).is_square())
    assert gcd(*rad) == 1
    print("Quadratic points and restrictions of mask 64:", sorted(points))
    primes = [
        int(p) for p in prime_range(3, 2400) if all(z % p for z in rad + sum(coord, []))
    ]

    def word(z):
        return sum(int(legendre(z, p) < 0) << i for i, p in enumerate(primes))

    k = [word(z) for z in rad]
    d = [[word(z) for z in r] for r in coord]
    G = [[xor(d[i][j] for i in inds(t)) for j in range(4)] for t in range(128)]
    assert rank(k) == 5
    rr = list(range(1, 32)) + list(range(64, 96))
    for r in rr:
        assert rank(k + G[r]) == 9
        if r != 16:
            assert rank(k + G[16] + G[r]) == 13
        for c in range(1, 16):
            B = [xor(d[i][j] for j in inds(c)) for i in range(4)]
            assert rank(k + G[r] + B) > 9
    print(
        "Gluing ranks:",
        len(primes),
        "test primes, 63 labels, 62 pairs, 945 noncontainments.",
    )


def unit(x, p):
    v = 0
    while x % p == 0:
        v += 1
        x //= p
    return 2 * (v % 2) + int(legendre(x, p) < 0)


def basic():
    assert rank(sum(int(a < 0) << j for j, a in enumerate(z)) for z in coord[:5]) == 2
    low = []
    for p in sorted(support):
        assert ZZ(p).is_prime(proof=True)
        if p == 2:
            low.append(p)
            continue
        if (
            rank(sum(unit(a, p) << (2 * j) for j, a in enumerate(z)) for z in coord[:5])
            < 4
        ):
            low.append(p)
        else:
            assert any(unit(d, p) == 0 for d, _ in points.values())
    assert len(low) == 45
    assert [xor(unit(coord[j][i], 106207) for j in inds(112)) for i in range(4)] == [
        1,
        1,
        1,
        0,
    ]
    rows = [
        sum((unit(coord[j][i], 106207) >> 1) << j for j in range(7)) for i in range(4)
    ]
    assert rows == [5, 0, 5, 0]
    for x in sum(coord, []):
        assert x
        x = abs(x)
        for q in support:
            while x % q == 0:
                x //= q
        assert x == 1
    print(
        "Valuation rows at 106207:", rows, "support checked for all seven generators."
    )
    print("Full rational local images: real and 27 odd primes.")
    return low


def local(low, extra, witness=None):
    import localpoints as lp
    import local_lift as ll
    from local47 import half

    assert W == lp.W
    ll.install()
    ll.pts0 = lambda p: (
        ll.dyadic(760 + extra)
        if p == 2
        else lp.oddpoint(p, (260 if p < 17 else 154) + extra)
    )

    def image(p):
        _, records = ll.shifted(p)
        P = None
        for pt in records:
            l, z, Y, _ = pt
            if p != 2 and z.parent().degree() != 1:
                continue
            assert all(ll.ev(pt, i, p, True).is_square() for i in range(4))
            b, c, u, v = lp.pt_at(l, z)
            C = (b, c, -u, -v) if l else (b, c, u, v)
            H = lp.trans(ll.tangent(Y)[0], [], C, [])[0]
            if p == 2:
                assert all(x.polynomial()[1] == 0 for x in H)
                H = tuple(x.polynomial()[0] for x in H)
            if P is not None:
                assert P == H
            P = H
        assert P is not None
        assert p != 2 or {l for l, *_ in records} == {0, 1}
        return P

    def symbol(x, p):
        assert x.precision_relative() > 10
        a = x.unit_part()
        if p == 2:
            return (
                4 * int(x.valuation() % 2) + {1: 0, 3: 3, 5: 2, 7: 1}[int(a.residue(3))]
            )
        return 2 * int(x.valuation() % 2) + int(not a.is_square())

    def vec(P, p):
        return tuple(symbol(lp.U(P, w), p) for w in W[:4])

    def kummer(K, p):
        rows = [tuple(symbol(K(x), p) for x in v) for v in coord[:5]]
        return [
            tuple(xor(rows[j][i] for j in inds(m)) for i in range(4)) for m in range(32)
        ]

    def divide(P, K):
        Q = half(P, K)
        lp.check(Q)
        assert tuple(map(K, P)) == ll.tangent(Q)[0]
        return Q

    def trials(P, i, p):
        F = P[0].parent()
        d, (b, c, u, v) = points[i]
        r = F(d).sqrt()
        z = F(QQ(cert["curve"]["P0_W"]))
        y = F(lp.fvalue(z)).sqrt()
        for sign in [1, -1]:
            C = (F(b), F(c), sign * r * u, sign * r * v)
            lp.check(C)
            Y = divide(lp.trans(P, [], C, [])[0], F)
            for m in range(32):
                H = Y
                for j in inds(m & 15):
                    H = lp.ptadd(H, F(W[j]), F(0))
                if m & 16:
                    H = lp.ptadd(H, z, y)
                yield sign, m, H

    preferred = {
        2: 13,
        13: 25,
        47: 13,
        79: 9,
        97: 9,
        283: 9,
        383: 9,
        463: 25,
        1619: 16,
        1777: 9,
        4051: 9,
        8677: 13,
        26339: 9,
        83257: 9,
        1680421: 13,
        4919737: 16,
        13516423: 13,
    }
    for p in low:
        P = image(p)
        F = P[0].parent()
        i = preferred.get(p, 0)
        if p not in [137, 106207]:
            classes = kummer(F, p)
            for s, m, H in trials(P, i, p):
                if any(vec(H, p)):
                    continue
                g = vec(divide(H, F), p)
                if g in classes:
                    if witness is not None:
                        witness(p, i, s, F, vec(H, p), "split")
                    print(
                        "Split",
                        p,
                        "chart",
                        i,
                        "local choices",
                        s,
                        m,
                        classes.index(g),
                        flush=True,
                    )
                    break
            else:
                raise ArithmeticError(p)
            continue
        if p == 106207:
            total = 0
            for j in points:
                assert F(points[j][0]).is_square()
                for _, _, H in trials(P, j, p):
                    classes = {0}
                    for a in vec(H, p):
                        classes |= {b ^ a for b in classes}
                    assert 1 in classes
                    total += 1
            assert total == 320
            print(
                "Forced unramified quadratic subextension at",
                p,
                "in",
                total,
                "local fibres.",
            )
        # First use an unramified quadratic extension. At 137 also
        # exhibit a totally ramified compositum by taking sqrt(137).
        for k in [1, 2] if p == 137 else [1]:
            u = next(j for j in range(2, 500) if legendre(j, p) < 0)
            K = lp.dual(p, F, u if k == 1 else p)[0]
            assert K.degree() == 2
            classes = kummer(K, p)
            found = False
            for s, m, H in trials(P, i, p):
                if set(vec(H, p)) - {0} != {k}:
                    continue
                g = vec(divide(H, K), p)
                for t, row in enumerate(classes):
                    A = {x ^ y for x, y in zip(g, row)} - {0}
                    if k == 1 and A <= {1} or k == 2 and A in [{2}, {3}]:
                        if witness is not None:
                            witness(
                                p,
                                i,
                                s,
                                F,
                                vec(H, p),
                                "unramified" if k == 1 else "ramified",
                            )
                        print(
                            "Additional",
                            p,
                            "first code",
                            k,
                            "second nonzero codes",
                            sorted(A),
                            "local choices",
                            s,
                            m,
                            t,
                            flush=True,
                        )
                        found = True
                        break
                if found:
                    break
            assert found
    print(
        "Checked 43 split places and 3 exceptional completions, extra precision", extra
    )


def run(witness=None):
    roots_and_ranks()
    low = basic()
    start = os.getcwd()
    with tempfile.TemporaryDirectory(prefix="septuple-fields-") as name:
        try:
            os.chdir(name)
            shutil.copyfile(ROOT / "higher3457/norm.json", "norm.json")
            Path("rational.json").write_text(
                json.dumps(read(ROOT / "sixteen3457/data/factors.json")["32"])
            )
            for extra in (0, 43):
                local(low, extra, witness)
        finally:
            os.chdir(start)


if __name__ == "__main__":
    run()
