"""Independent finite-field check of the family rule and the 4,485-row table.

Run in this directory after ceiling.py. Uses only Python's standard library.
The definition and claims being checked are cited in FORCING.md.
"""

import csv
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import isqrt, prod
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions required")

ROWS = Path(__file__).resolve().parents[1] / "last-pair/tables/screen.csv"
assert (
    sha256(ROWS.read_bytes()).hexdigest()
    == "c744cfa36006fcf6364039c704e44a83ff2f8f9d7917a66e64fb0b53966330d7"
)
anchor = (Q(-55, 36), Q(-27, 20), Q(5, 9))


def is_square(x):
    return (
        x >= 0
        and isqrt(x.numerator) ** 2 == x.numerator
        and isqrt(x.denominator) ** 2 == x.denominator
    )


def load():
    table = {}
    with ROWS.open() as f:
        for record in csv.DictReader(f):
            v = tuple(map(Q, record["canonical_values"].split()))
            assert len(v) == len(set(v)) == 6 and all(v)
            assert all(is_square(1 + a * b) for a, b in combinations(v, 2))
            expected = list(map(int, record["primes"].split()))
            assert prod(expected) == int(record["M"])
            label = record["id"]
            assert label not in table
            table[label] = ([(a.numerator, a.denominator) for a in v], expected, [])
    assert len(table) == 4485
    return table


def primes():
    for p in range(3, 9644, 2):
        if all(p % j for j in range(3, isqrt(p) + 1, 2)):
            yield p


def local(p):
    # Precompute the self-pair test. With one nonzero entry c,
    # 1+c² a square would give a nonzero admissible residue c.
    sq = bytearray(p)
    for x in range((p + 1) // 2):
        sq[x * x % p] = 1
    inv = [0, 1]
    for i in range(2, p):
        inv.append((-(p // i) * inv[p % i]) % p)
    reject = [False] + [bool(sq[(1 + c * c) % p]) for c in range(1, p)]
    return inv, sq, reject


def forcing(v, p, sq):
    # In a D(1)-tuple two nonzero entries can coincide only if they
    # already fail the self-pair test. Allow zeros throughout.
    vals = [c for c in v if c]
    if not vals or all(sq[c] == sq[vals[0]] for c in vals):
        return False
    for u in range(1, p):
        for c in vals:
            if not sq[(1 + c * u) % p]:
                break
        else:
            return False
    return True


def sample_step(table, p, inv, sq, reject):
    for row, _, got in table.values():
        residues = []
        for a, b in row:
            t = inv[b % p]
            if not t:
                break
            c = (a * t) % p
            if reject[c]:
                break
            residues.append(c)
        else:
            if forcing(residues, p, sq):
                got.append(p)


def at_eleven():
    # Double with the tangent law and compute the other two abscissae
    # by chords. All calculations up to reduction are rational.
    def twice(x, y):
        m = (3 * x * x + 1202 * x - 4469256) / (2 * y)
        u = m * m - 601 - 2 * x
        return u, m * (x - u) - y

    x, y = twice(*twice(Q(0), Q(53460)))
    assert x.denominator % 121 == 0 and y.denominator % 1331 == 0
    v = (
        anchor
        + (Q(0),)
        + tuple((Q(53460 + j * 15876, 1296) ** 2 - 1897) / 1485 for j in (1, -1))
    )
    residues = [a.numerator * pow(a.denominator, -1, 11) % 11 for a in v]
    assert sorted(residues) == [0, 0, 1, 3, 8, 10]
    assert forcing(residues, 11, local(11)[1])


def family_step(p, inv, sq, reject):
    # Walk the odd coset by adding 2P. The two translated abscissae
    # are evaluated together using the chords to S and -S.
    A = [(q.numerator * inv[q.denominator % p]) % p for q in anchor]
    if any(reject[c] for c in A):
        return None
    start = (0, 53460 % p)
    r = 28656 * inv[25 % p] % p
    s = -693396 * inv[125 % p] % p
    scale = inv[1485 % p]
    assert s * s % p == ((r + 2673) * (r - 972) * (r - 1100)) % p
    cur = start
    hit = []
    poles = []
    for j in range(p + 2 + isqrt(4 * p)):
        if cur is None or (cur[0] - 1296) % p == 0:
            poles.append(2 * j + 1)
        else:
            x, y = cur
            h = x * scale % p
            if not reject[h]:
                m = inv[(x - 1296) % p] ** 2 % p
                a = (((y - 15876) ** 2 * m - 1897 - x) * scale) % p
                b = (((y + 15876) ** 2 * m - 1897 - x) * scale) % p
                if not reject[a] and not reject[b] and forcing(A + [h, a, b], p, sq):
                    hit.append(2 * j + 1)
        if cur is None:
            cur = (r, s)
        else:
            x, y = cur
            if x == r and (y + s) % p == 0:
                cur = None
            else:
                slope = (
                    (y - s) * inv[(x - r) % p]
                    if x != r
                    else (3 * x * x + 1202 * x - 4469256) * inv[(2 * y) % p]
                )
                u = (slope * slope - 601 - x - r) % p
                cur = (u, (slope * (x - u) - y) % p)
        if cur == start:
            return (2 * (j + 1), hit, poles) if hit else None
    raise AssertionError("The period exceeded Hasse's bound")


def main():
    at_eleven()
    table = load()
    family = {}
    for p in primes():
        inv, sq, reject = local(p)
        sample_step(table, p, inv, sq, reject)
        if p >= 13:
            res = family_step(p, inv, sq, reject)
            if res:
                family[p] = res
    assert family == {
        13: (6, [1, 3, 5], []),
        31: (18, [1, 5, 7, 11, 13, 17], [3, 9, 15]),
        37: (18, [1, 5, 7, 11, 13, 17], [3, 9, 15]),
        59: (12, [1, 3, 5, 7, 9, 11], []),
        73: (12, [1, 3, 5, 7, 9, 11], []),
        239: (38, [5, 33], []),
    }
    print("Odd classes (modulus, forcing, poles)", family)
    more = []
    allprimes = set()
    counts = 0
    for label, (_, target, got) in table.items():
        assert target == [p for p in got if p < 368]
        more.extend((p, label) for p in got if p >= 368)
        counts += bool(got)
        allprimes.update(got)
    assert sorted(more) == [(373, "S0435"), (541, "S1913")]
    assert counts == 2468 and len(allprimes) == 62
    assert table["S3457"][2] == [11, 13, 31, 37, 59, 73, 239]
    print("4485 sextuples, 2468 nonempty rows, 62 primes, additions", sorted(more))


if __name__ == "__main__":
    main()
