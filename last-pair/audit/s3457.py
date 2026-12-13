"""Replay the independent proof on the S3457 row.

    c++ -std=c++17 -O3 s3457.cpp -o check3457
    python3 s3457.py census.csv ./check3457

A single S3457.csv row without a header is also accepted.
"""

import csv
import subprocess
import sys
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, prod

ROW = "2cf488baf01757d7c5479ade65a901bdfd619fe01552b910977ea16e3a2c8584"
EXPECTED = (578620707344443453738109633, 41287680, 989692841, 715088868)
CONTROL = (25238777, 3840, 49370, 35652)
CHECKS = [
    103,
    71,
    199,
    191,
    151,
    109,
    107,
    43,
    41,
    29,
    293,
    181,
    173,
    149,
    139,
    131,
    127,
    113,
]


def audit_small(limit):
    """Compare direct search, two-sided Farey search and a signed remainder chain."""
    cases = points = 0
    for R in range(1, limit + 1):
        for w in range(R):
            if gcd(w, R) != 1:
                continue
            cases += 1
            brute = set()
            for i in range(1, (R + 1) // 2):
                k = (R - 1) // (2 * i)
                for j in range(-k, k + 1):
                    if j and (w * i - j) % R == 0 and gcd(i, j) == 1:
                        brute.add((i, j))
            if R == 1:
                assert not brute
                continue

            def admissible(d, h, modulus=R):
                return h and d > 0 and 2 * d * abs(h) < modulus and gcd(d, h) == 1

            farey = set()
            l, u, L, H = 1, 1, w, R - w
            while L and H:
                assert l * H + u * L == R
                for d, h in ((l, L), (u, -H)):
                    if admissible(d, h):
                        farey.add((d, h))
                if L >= H:
                    k, L = divmod(L, H)
                    l += k * u
                else:
                    k, H = divmod(H, L)
                    u += k * l
            euclid = set()
            a, b, i, j = 0, R, 1, w
            while j:
                if admissible(abs(i), j):
                    euclid.add((abs(i), j if i > 0 else -j))
                q, p = divmod(b, j)
                a, b, i, j = i, j, a - q * i, p
            assert brute == euclid == farey, (R, w, brute, euclid, farey)
            points += len(brute)
    print(
        "small moduli through",
        limit,
        "primitive slopes",
        cases,
        "short primitive points",
        points,
    )


def square(q):
    return (
        q >= 0
        and isqrt(q.numerator) ** 2 == q.numerator
        and isqrt(q.denominator) ** 2 == q.denominator
    )


def slope_table(base, p):
    """Evaluate the rational expression at [1:z], handling the pole separately."""

    def residue(q):
        return q.numerator * pow(q.denominator, -1, p) % p

    residues = {k * k % p for k in range(p)}
    values = [residue(a * Q(36, 5)) for a in base]
    keep = []
    for z in range(1, p):
        if z == 1:
            ok = all(b in residues for b in values)
        else:
            t = z * pow((z - 1) ** 2, -1, p) % p
            ok = all((1 + b * t) % p in residues for b in values)
        if ok:
            keep.append(z)
    return keep


def run(base, binary, control):
    data = "".join(f"{x.numerator} {x.denominator}\n" for x in base)
    if control:
        base = tuple(x for x in base if x != Q(-27, 20))
    cmd = [binary] + (["control"] if control else [])
    result = subprocess.run(
        cmd, input=data, text=True, stdout=subprocess.PIPE, check=True
    )
    print("control" if control else "complete sextuple")
    print(result.stdout, end="")
    tables = {}
    after = []
    params = {}
    record = {}
    for line in result.stdout.splitlines():
        key, *cols = line.split()
        if key == "mod":
            p = int(cols[0])
            assert p not in tables and int(cols[2]) == len(cols[3:])
            tables[p] = list(map(int, cols[3:]))
            assert tables[p] == slope_table(base, p)
        elif key == "after":
            after.append(tuple(map(int, cols)))
        elif key == "parameter":
            r, s, n = map(int, cols)
            assert gcd(r, s) == 1 and s > 0 and r != s and r
            params[Q(r, s)] = n
            x = Q(36 * r * s, 5 * (s - r) ** 2)
            assert (
                x == Q(-27, 20)
                and x not in base
                and all(square(1 + x * a) for a in base)
            )
        else:
            words = [key] + cols
            assert len(words) % 2 == 0
            record.update({k: int(v) for k, v in zip(words[::2], words[1::2])})
    primes = list(tables)
    assert primes[-len(CHECKS) :] == CHECKS
    build = primes[: -len(CHECKS)]
    assert len(build) == (3 if control else 13)
    expected = prod(2 + len(tables[p]) for p in build) // (1 if control else 2)
    assert record["P"] == prod(build) and record["bound"] == record["P"] // 10
    assert record["crt"] == expected == record["expected"]
    assert tuple(record[k] for k in ("P", "crt", "euclidean", "short")) == (
        CONTROL if control else EXPECTED
    )
    assert record["survivors"] == sum(params.values()) and record[
        "reduced_parameters"
    ] == len(params)
    if control:
        assert params == {Q(-3): 48, Q(-1, 3): 48}
        counts = [3304, 268, 132, 100] + [96] * 14
        print("control value -27/20 recovered")
    else:
        assert not params
        counts = [25329957, 1298782, 36453, 992, 37, 2] + [0] * 12
    assert after == list(zip(CHECKS, counts))


def main(path, binary):
    with open(path, newline="", encoding="utf-8") as f:
        (row,) = [r[1] for r in csv.reader(f) if r and r[0] == "S3457"]
    assert sha256(row.encode("ascii")).hexdigest() == ROW
    base = tuple(map(Q, row.split()))
    assert len(base) == len(set(base)) == 6 and 0 not in base and Q(5, 9) in base
    assert all(square(1 + a * b) for a, b in combinations(base, 2))
    print("S3457, all fifteen pairs checked")
    audit_small(127)
    run(base, binary, True)
    run(base, binary, False)
    print(
        "No nonzero extension with reduced numerator of absolute value at most",
        EXPECTED[0] // 10,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    main(*sys.argv[1:])
