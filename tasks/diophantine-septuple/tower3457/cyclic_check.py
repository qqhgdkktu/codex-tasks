"""Odd local certificate excluding corestriction from all stable cyclic order-four subgroups.
Run with ordinary Python 3.10+ and the path to the septuple task root.
"""

import json
from pathlib import Path
from math import isqrt, prod
import sys

if not __debug__:
    raise SystemExit("Assertions required.")
PLACES = (5, 53, 67, 71, 101, 107, 113)
FUNCTIONALS = (42, 5, 32, 40, 8, 2, 2)
EXPECTED = (108, 10, 63, 27, 87, 99, 9)


def local(x, p):
    assert x
    v = 0
    while x % p == 0:
        v += 1
        x //= p
    return 2 * (v % 2) + int(pow(x, (p - 1) // 2, p) == p - 1)


def pairing(x, y, p):
    return (
        (x >> 1) * (y & 1) + (y >> 1) * (x & 1) + (x >> 1) * (y >> 1) * ((p - 1) // 2)
    ) % 2


def twist(m, j):
    return sum((m >> i) & 1 for i in range(4) if i != j) % 2


def evaluate(mask, coeff):
    return (mask & sum(a << (2 * i) for i, a in enumerate(coeff))).bit_count() % 2


def check(root):
    crt = json.loads(
        (root / "unbounded/genus2/certificates/fast_cert.json").read_text()
    )
    basis = crt["selmer"]["basis"]
    W = list(map(int, crt["curve"]["quintic_roots"]))
    assert [t["label"] for t in basis] == [
        "T1",
        "T2",
        "T3",
        "T4",
        "D0",
        "eps_1",
        "eps_2",
    ]
    B = [list(map(int, t["coords"][:4])) for t in basis]
    # The first four rows must be Kummer coordinates of the finite branch points.
    for i in range(4):
        for j in range(4):
            q = W[i] - W[j] if i != j else prod(W[i] - x for x in W if x != W[i])
            h = q * B[i][j]
            assert h > 0 and isqrt(h) ** 2 == h
    out = []
    for p, s in zip(PLACES, FUNCTIONALS):
        assert p > 2 and all(p % d for d in range(2, isqrt(p) + 1))
        count = 0
        for m in range(1, 16):
            roots = [
                local(
                    (-1) ** twist(m, j) * prod(B[i][j] for i in range(4) if m >> i & 1),
                    p,
                )
                for j in range(4)
            ]
            for a in range(4):
                if any(pairing(a, x, p) for x in roots):
                    continue
                count += 1
                assert not evaluate(s, [a if m >> i & 1 else 0 for i in range(4)])
        row = 0
        for i, b in enumerate(B):
            vector = [
                local(prod(b[j] for j in range(4) if j != h), p) for h in range(4)
            ]
            assert vector == [local(int(n), p) for n in basis[i]["characters"]]
            row |= evaluate(s, vector) << i
        print(p, "mask", s, "allowed pairs", count, "row", row)
        out.append(row)
    assert tuple(out) == EXPECTED
    kernel = [j for j in range(128) if all((r & j).bit_count() % 2 == 0 for r in out)]
    assert kernel == [0]
    print("Selmer kernel", kernel)


if __name__ == "__main__":
    check(Path(sys.argv[1]))
