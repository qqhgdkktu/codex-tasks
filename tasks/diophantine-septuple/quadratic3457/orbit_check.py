"""Check the extensions of V3, V7, V9 and V11. Use a fresh interpreter per model."""

import csv
import json
import sys
from itertools import combinations
from math import lcm

import parameters

if not __debug__:
    raise RuntimeError("Enable assertions.")
if len(sys.argv) not in [2, 3] or sys.argv[1] not in ("3", "7", "9", "11"):
    raise SystemExit(
        "Use python3 -B orbit_check.py 3|7|9|11 [directory-with-Flynn-sources]"
    )
n = parameters.INDEX = int(sys.argv[1])

from corrections import calculate
from data import AUX, HERE, L, Q, T, U, V, W, dE, packet, support, val, valuation
from kummer import B, delta, dup, f, theta
from selmer import verification
from sieve import P, mul, point, sieve
from slopes import run


def check_disks(M):
    periods = {int(p): r for p, r in packet["periods"].items()}
    assert M % (3 * lcm(n - 1, n + 1)) == 0
    simple = []
    special = []
    margin0 = []
    small = []
    for p in sorted(support + [AUX]):
        pairs = [(i, j) for i, j in combinations(range(5), 2) if (W[i] - W[j]) % p == 0]
        if p > 13 and V % p and len(pairs) == 1:
            i, j = pairs[0]
            if val(T[i], p) == val(T[j], p) == 0 and val(T[i] - T[j], p) == 1:
                assert dE % p and (U - W[i]) % p and 1485 % p
                simple.append(p)
                if L % p == 0:
                    special.append((p, i, j))
                continue
        if p < 13:
            r = {2: 3, 3: 12, 5: 2, 7: 6, 11: 4}[p]
            x, y = mul(r, P)
            s = val(-x / y, p)
            assert s >= 1 and (val(x, p), val(y, p)) == (-2 * s, -3 * s)
        else:
            assert dE % p
            r, s = periods[p], 1
            assert r > 0 and mul(r, point(P, p), p) is None
        assert M % r == 0
        e = s + valuation(M // r, p)
        b = min(
            valuation(4469256, p) + 2 * e,
            valuation(5715943200, p) + 4 * e,
            valuation(106920, p) + e,
        ) - valuation(1485, p)
        d = b + valuation(V, p) - valuation(2 * L, p)
        assert b >= 1 and min(val(t, p) + b for t in T[:5]) > 2 * val(2, p)
        if p == AUX:
            assert b >= 2
        if d > 0:
            small.append((p, b))
            continue
        assert d == 0 and p > 13 and (val(V, p), val(L, p)) == (1, 2)
        assert sum(val(t, p) == 1 for t in T[:5]) == 1
        assert sum((w - U) % p == 0 for w in W) == 4
        assert 3 * lcm(n - 1, n + 1) % r == 0
        h = -(f[2] + 2 * f[3] * U + 4 * f[4] * U**2 + 6 * U**3)
        # Equality case: the first quartic on the reduced difference is 4*c^3.
        assert all(
            (dup((1, 2 * U, U * U, h + z))[0] - 4 * z**3) % p == 0 for z in range(5)
        )
        margin0.append(p)
    assert len(simple) + len(margin0) + len(small) == 1 + len(support)
    print("Simple collisions", len(simple), "with L divisible", special)
    print("Strict depths (prime, lower bound)", small)
    print("Boundary checked by quartic interpolation", len(margin0), margin0)


row = next(csv.reader((HERE / f"V{n}.csv").open()))
assert row[0] == f"V{n}" and tuple(map(Q, row[1].split())) == T
print("Orbit", n, "prime", AUX)
assert len(packet["sieve"]) == {3: 18, 7: 15, 9: 14, 11: 14}[n]
assert (
    sum(row[1] for row in packet["sieve"].values()) == {3: 22, 7: 30, 9: 15, 11: 15}[n]
)
print("Dimensions", verification(packet["selmer"]))
check_disks(sieve())
for u in range(9):
    F = sum(a * u**j for j, a in enumerate(f))
    G = sum(j * a * u ** (j - 1) for j, a in enumerate(f) if j)
    D = dup(theta(u))
    assert D[0] == 4 * F and D[3] == G**2 - 4 * F * (
        f[2] + 2 * f[3] * u + 4 * f[4] * u**2 + 6 * u**3
    )
if len(sys.argv) == 3:
    from pathlib import Path

    import check_flynn

    check_flynn.D = Path(sys.argv[2])
    assert check_flynn.forms(f) == (B, delta)
    print("External formula specializations reproduced.")
mu = calculate()
assert {k: {str(a): b for a, b in u.items()} for k, u in mu.items()} == json.loads(
    (HERE / "mu.json").read_text()
)
print("Nonzero corrections", list(map(len, mu.values())))
result = run(AUX, verbose=True)
print("p NJ NE globalJ globalE localJ localE residue", *result)
assert (
    result
    == {
        3: (83, 8016, 84, 43, 59, 74, 27, 71),
        7: (101, 8400, 120, 18, 79, 45, 90, 96),
        9: (83, 6672, 84, 9, 59, 76, 27, 35),
        11: (83, 7008, 84, 48, 59, 37, 27, 30),
    }[n]
)
