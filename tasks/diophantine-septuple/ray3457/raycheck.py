"""Finite checks for the ray-class lifting argument. Standard Python 3.11+.

Usage: python3 -B raycheck.py /path/to/tasks/diophantine-septuple
No repository module is imported. The transport identities remain separate inputs.
"""

import functools
import json
import operator
import sys
from collections import Counter
from itertools import combinations
from math import isqrt, prod
from pathlib import Path
from zipfile import ZipFile

if not __debug__:
    raise SystemExit("Assertions are required.")


def primes(n):
    return [p for p in range(3, n, 2) if all(p % q for q in range(3, isqrt(p) + 1, 2))]


def bit(x, p):
    s = pow(x, (p - 1) // 2, p)
    assert s in (1, p - 1)
    return int(s != 1)


def rank(vectors):
    basis = {}
    for x in vectors:
        while x:
            t = x.bit_length()
            if t not in basis:
                basis[t] = x
                break
            x ^= basis[t]
    return len(basis)


def signatures(nums, ps):
    ps = [p for p in ps if all(t % p for t in nums)]
    return [sum(bit(x, p) << j for j, p in enumerate(ps)) for x in nums]


def finite():
    # Coordinates are (sigma bit, rho bit, four d_sigma bits, four d_rho bits).
    # Inert types A and B have their own prescribed affine blocks.
    counts = Counter()
    for b in range(16):
        for c in range(16):
            A = {1 | (b << 2) | (v << 6) for v in range(16)}
            B = {2 | (v << 2) | (c << 6) for v in range(16)}
            AB = {x ^ y for x in A for y in B}
            assert AB == {3 | (v << 2) for v in range(256)}
            AA = {x ^ y for x in A for y in A}
            BB = {x ^ y for x in B for y in B}
            AAB = {x ^ y for x in AA for y in B}
            ABB = {x ^ y for x in A for y in BB}
            AABB = {x ^ y for x in AA for y in BB}
            assert AB | AAB | ABB | AABB == set(range(1024))
            # The first prime may also split in E, provided it splits in F
            # in one embedding and d_rho=0 or d_sigma=0 (see Proposition 3).
            C = {v << 2 for v in range(16)}
            D = {v << 6 for v in range(16)}
            one = A | B
            two = {x ^ y for x in one | C | D for y in one}
            three = {x ^ y for x in C for y in AA}
            assert one | two | three == set(range(1024))
            counts.update(
                [1 if t in one else 2 if t in two else 3 for t in range(1024)]
            )
    print(
        "Affine pairs, target vectors per pair, cases:", 256, 1024, sum(counts.values())
    )
    print(
        "All covered by at most four inert primes, or by three with a split auxiliary prime."
    )
    print(
        "First occurrence by length in the displayed construction:",
        sorted(counts.items()),
    )


def sample(d, a, cols, delta, mask, ps):
    # F_p[t]/(t^2-a_2). Select primes p=3 mod 4 to use an elementary square root.
    results = []
    for p in ps:
        if p % 4 != 3 or pow(d, (p - 1) // 2, p) != 1:
            continue
        r = pow(d, (p + 1) // 4, p)
        for r0 in (r, p - r):
            vals = [(x + y * r0) % p for x, y in a]
            if not all(vals) or sum(bit(x, p) << j for j, x in enumerate(vals)) != mask:
                continue
            h = vals[2]
            roots = []
            for j, x in enumerate(vals):
                pure = (mask >> j) & 1
                w = pow(x * (pow(h, -1, p) if pure else 1), (p + 1) // 4, p)
                assert (w * w * (h if pure else 1) - x) % p == 0
                roots.append((w, pure))
            terms = [(1, 0)]
            for w, pure in roots:
                terms += [
                    ((x * w * (h if pure and e else 1)) % p, e ^ pure) for x, e in terms
                ]
            sig = 0
            for j, g in enumerate(cols):
                pair = [0, 0]
                for i, (w, e) in enumerate(terms):
                    pair[e] += w * (g[2 * i] + r0 * g[2 * i + 1])
                x, y = pair[0] % p, pair[1] % p
                n = (x * x - h * y * y) % p
                if not n:
                    break
                sig |= (bit(n, p) ^ bit(delta[j], p)) << j
            else:
                results.append((p, r0, sig))
                break
        if len(results) == 2:
            assert results[0][2] == results[1][2]
            return results
    raise AssertionError("Two usable primes not found")


def check(root):
    read = lambda rel: json.loads((root / rel).read_text())
    selmer = read("unbounded/genus2/certificates/fast_cert.json")["selmer"]
    basis = [list(map(int, row["coords"][:4])) for row in selmer["basis"]]
    assert [row["label"] for row in selmer["basis"]] == [
        "T1",
        "T2",
        "T3",
        "T4",
        "D0",
        "eps_1",
        "eps_2",
    ]
    D = {int(i): int(z["d"]) for i, z in read("fibres3457/points.json").items()}
    targets = read("upper3457/selection.json")["fields"]
    assert len(D) == 5 and len(targets) == 13
    support = set(selmer["support"])
    assert len(support) == 72 and 2 in support
    primes0 = primes(2400)
    nums = list(D.values()) + functools.reduce(operator.iadd, basis, [])
    vals = signatures(nums, primes0)
    base = vals[:5]
    assert rank(base) == 5

    def delta(m):
        return [prod(basis[j][i] for j in range(7) if (m >> j) & 1) for i in range(4)]

    def xor(items):
        v = 0
        for x in items:
            v ^= x
        return v

    masks = {
        m: [xor(vals[5 + 4 * j + i] for j in range(7) if m >> j & 1) for i in range(4)]
        for m in range(128)
    }
    labels = [*range(1, 32), *range(64, 96)]
    for m in labels:
        assert rank(base + masks[m]) == 9
        if m != 16:
            assert rank(base + masks[m] + masks[16]) == 13
        for c in range(1, 16):
            extra = [
                xor(row[i] for i in range(4) if (c >> i) & 1)
                for row in (masks[1], masks[2], masks[4], masks[8])
            ]
            assert rank(base + masks[m] + extra) > 9
    print(
        "Independent rank checks: D=5, 63 ranks of 9, 62 ranks of 13, 945 noncontainments."
    )
    for m, n in combinations((11, 7, 12), 2):
        assert rank(base + masks[m] + masks[n]) == 13
    print("D plus each pair from 11, 7, 12 has rank 13.")
    norders = 0
    for m in range(1, 16):
        group = {0}
        for j in range(4):
            if (m >> j) & 1:
                group |= {x ^ 15 ^ (1 << j) for x in group}
        assert len(group) == 2 ** m.bit_count()
        attached = {0, 15 ^ (m & -m)}
        while attached != group:
            new = {
                t
                for t in group - attached
                if any(
                    rank(base + masks[r ^ s] + masks[r ^ t]) == 13
                    for r, s in combinations(attached, 2)
                )
            }
            assert new, (m, group, attached)
            attached |= new
        norders += 1
    print("Independently connected coordinate groups:", norders)
    ps = [p for p in primes(30000) if p not in support and all(u % p for u in nums)]
    models = {}
    seen_models = set()
    for l, d in D.items():
        with ZipFile(root / "upper3457" / f"models-{l}.zip") as z:
            for name in z.namelist():
                data = json.loads(z.read(name))
                assert data["d"] == d and data["l"] == l
                m = data["m"]
                assert (l, m) not in seen_models
                seen_models.add((l, m))
                a = [tuple(map(int, row)) for row in data["a"]]
                assert len(a) == 4 and len(data["g"]) == 4
                norms = [x * x - d * y * y for x, y in a]
                assert rank(signatures(norms, primes0)) == 4
                if not any((l, m) == tuple(rec[:2]) for rec in targets):
                    continue
                cols = [[int(s, 16) for s in row] for row in data["g"]]
                assert all(len(col) == 32 for col in cols)
                goodps = [p for p in ps if all(int(u) % p for u in data["twist"])]
                pair = [
                    sample(d, a, cols, delta(label), mask, goodps)
                    for label, mask in [(11, 4), (12, 12)]
                ]
                models[l, m] = pair
    assert len(models) == 13
    assert len(seen_models) == 132
    print(
        "Direct rank 4 of four rational norms for every middle model:", len(seen_models)
    )
    print(
        "Index, b_sigma, b_rho, two sample primes of each type (decimal masks, first bit low)."
    )
    for i, (l, m, _) in enumerate(targets):
        u, v = models[l, m]
        print(i, u[0][2], v[0][2], *[p for p, r, b in u + v])


if __name__ == "__main__":
    finite()
    check(Path(sys.argv[1]))
