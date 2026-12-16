"""Cross-check numerical inputs to rStation 222 v2 and 224 v1, Table 1."""

import csv
import json
from fractions import Fraction as Q
from io import StringIO
from itertools import combinations, permutations
from math import isqrt, prod
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable assertions.")
HERE = Path(__file__).resolve().parent


def tag(L):
    # For each ordered triple send (a,b,c) to (0,1,infinity).
    return min(
        tuple(
            sorted(
                (x - a) * (b - c) / ((x - c) * (b - a)) for x in L if x not in (a, b, c)
            )
        )
        for a, b, c in permutations(L, 3)
    )


def check(L):
    assert len(set(L)) == len(L) == 6 and all(L)

    def sq(x):
        return x >= 0 and all(isqrt(n) ** 2 == n for n in [x.numerator, x.denominator])

    assert all(sq(a * b + 1) for a, b in combinations(L, 2))
    return tag(L)


def regular(a, b, c, d, e):
    return (a * b * c * d * e + 2 * a * b * c + a + b + c - d - e) ** 2 == 4 * (
        1 + a * b
    ) * (1 + a * c) * (1 + b * c) * (1 + d * e)


def trace(L, p):
    if any((v.denominator * v.numerator) % p == 0 for v in L):
        return None
    t = [v.numerator * pow(v.denominator, -1, p) % p for v in L]
    if len(set(t)) != 6:
        return None

    def chi(v):
        return {0: 0, 1: 1, p - 1: -1}[pow(v, (p - 1) // 2, p)]

    # Include the fibre at infinity.
    return -chi(prod(t)) - sum(chi(prod(a * z + 1 for a in t)) for z in range(p))


def separate(L, M):
    for p in range(3, 350, 2):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        t, u = trace(L, p), trace(M, p)
        if t is not None and u is not None and abs(t) != abs(u):
            return p, t, u
    raise AssertionError("No separating prime in test set.")


def run():
    data = json.loads((HERE / "rows.json").read_text())
    rows = {
        r[0]: list(map(Q, r[8:]))
        for r in list(
            csv.reader(StringIO((HERE.parent / "unbounded/results.csv").read_text()))
        )[1:]
    }
    tags = {check(v): k for k, v in rows.items()}
    X = rows["S3457"]
    assert len(rows) == 67 and sum(regular(*s) for s in combinations(X, 5)) == 3
    assert X == list(
        map(
            Q,
            next(
                csv.reader(StringIO((HERE.parent / "unbounded/S3457.csv").read_text()))
            )[1].split(),
        )
    )
    print("Local sextuples", len(rows), "regular quintuples in S3457", 3)
    seen = set()
    for source, count in [("222", 9), ("224", 20)]:
        same = []
        assert len(data[source]) == count
        for label, seq in data[source].items():
            Y = list(map(Q, seq))
            key = check(Y)
            assert key not in seen
            seen.add(key)
            if key in tags:
                assert Y == rows[tags[key]] and label == tags[key]
                same.append(label)
            p, t, u = separate(X, Y)
            print(source, label, "good prime and traces", p, t, u)
        print(source, "matched", len(same), *sorted(same))
    assert len(seen) == 29


if __name__ == "__main__":
    run()
