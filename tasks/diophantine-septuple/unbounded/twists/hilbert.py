"""Independent S3457 twist audit using local Hilbert-symbol constraints.

Usage: python3 hilbert.py S3457.csv twists.csv [--witnesses local.csv]
Only the Python standard library is needed. The witness selector may stop
early. Every retained row comes from an actual local point with nonzero y.
A deficient constraint matrix would cause an assertion failure.
"""

import argparse
import csv
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import isqrt, lcm, prod

FORCED = (11, 13, 31, 37, 59, 73, 239)
TWIST = (2, 3, 5, 7, 17, 19, 23, 29, *FORCED)
# Trial divisors for the coefficients of the given S3457 curve family.
# Each is checked for primality and complete division is verified.
DIVISORS = (
    2,
    3,
    5,
    7,
    11,
    13,
    17,
    19,
    23,
    29,
    31,
    37,
    41,
    43,
    47,
    53,
    59,
    61,
    67,
    71,
    73,
    79,
    89,
    97,
    101,
    103,
    107,
    109,
    113,
    127,
    131,
    137,
    199,
    223,
    239,
    241,
    283,
    311,
    337,
    367,
    383,
    419,
    461,
    463,
    563,
    769,
    821,
    967,
    1381,
    1571,
    1619,
    1627,
    1777,
    2011,
    2417,
    2521,
    4051,
    5107,
    6469,
    6551,
    8677,
    8803,
    9343,
    10069,
    10667,
    11743,
    12343,
    13171,
    13859,
    15299,
    26339,
    58603,
    62581,
    67993,
    71807,
    83257,
    106207,
    121493,
    132611,
    133271,
    182747,
    389761,
    598903,
    1056169,
    1680421,
    1807301,
    4919737,
    13516423,
    2332973483,
    2411342179,
)


def split(t, p):
    assert t
    n = 0
    while t % p == 0:
        t //= p
        n += 1
    return n, t


def factors(t):
    assert t
    t = abs(t)
    ret = set()
    for p in DIVISORS:
        if t % p == 0:
            ret.add(p)
            t = split(t, p)[1]
    assert t == 1
    return ret


def hs(a, b, p):
    """1 for a negative Hilbert symbol, 0 for a positive one."""
    assert a and b
    if not p:
        return int(a < 0 and b < 0)
    v, u = split(a, p)
    w, t = split(b, p)
    if p == 2:
        return (
            ((u - 1) // 2) * ((t - 1) // 2)
            + v * ((t * t - 1) // 8)
            + w * ((u * u - 1) // 8)
        ) % 2
    return (
        v * w * ((p - 1) // 2)
        + w * (pow(u, (p - 1) // 2, p) != 1)
        + v * (pow(t, (p - 1) // 2, p) != 1)
    ) % 2


def local_square(x, p):
    if not p:
        return x > 0
    v, u = split(x, p)
    return not v % 2 and (u % 8 == 1 if p == 2 else pow(u, (p - 1) // 2, p) == 1)


@cache
def nonsquare(p):
    for a in range(2, p):
        if pow(a, (p - 1) // 2, p) == p - 1:
            return a
    raise ArithmeticError("Not an odd prime")


def local_twist(D, p):
    # The global twist parameter is known to be squarefree.
    if not p:
        return -1 if D < 0 else 1
    t = p if D % p == 0 else 1
    u = D // t
    if p == 2:
        return t * (u % 8)
    return t * (1 if pow(u, (p - 1) // 2, p) == 1 else nonsquare(p))


def candidates(R, p):
    if not p:
        a, b, _ = sorted(R)
        yield Q(a + b, 2)
        return
    h = max(split(x - y, p)[0] for x, y in combinations(R, 2))
    # Approximate each branch class by a nearby point off the branch.
    for r in R:
        c = prod(r - t for t in R if t != r)
        yield Q(r + c * p ** (2 * h + 6))
    if p == 2:
        for i in range(1, 16, 2):
            yield Q(i, 4)
    for k in range(h + 4):
        for i in range(1, 66):
            if i % p:
                for r in R:
                    yield Q(r + (-1 if i % 2 else 1) * i * p**k)


def independent(row, span):
    while row:
        pivot = row & -row
        if pivot not in span:
            span[pivot] = row
            return True
        row ^= span[pivot]
    return False


def hilbert_row(q, p, Z):
    # The third Kummer coordinate is the product of the first two
    # modulo squares. Sum the three Hilbert pairings over F_2.
    return sum(
        hs(z, q[i] * q[2], p) << (2 * j + i) for j, z in enumerate(Z) for i in range(2)
    )


class Triple:
    def __init__(self, code, T):
        assert (
            len(code) == 3
            and code == "".join(sorted(set(code)))
            and set(code) <= set("0123456")
        )
        self.code = code
        a, b, c = [T[int(i)] for i in code]
        # Shift the last root to zero. A single square scales the x-axis.
        L = lcm((c - a).denominator, (c - b).denominator)
        self.R = tuple(int(x * L**2) for x in (c - a, c - b, Q(0)))
        self.bad = {2}
        for x, y in combinations(self.R, 2):
            self.bad.update(factors(x - y))
        # Use the same variable list for all twists of this triple.
        self.Z = (-1, *sorted(self.bad.union(TWIST)))
        self.width = 2 * len(self.Z)
        self.witness = {}

    def constraints(self, p, d):
        if (p, d) in self.witness:
            return tuple(v for _, v in self.witness[p, d])
        R = tuple(d * t for t in self.R)
        probe = (-1,) if not p else (-1, 2, 5) if p == 2 else (p, nonsquare(p))
        span = {}
        keep = []
        for x in candidates(R, p):
            if x in R:
                continue
            # Multiply by denominator squared. This works even for a
            # nonsquare denominator, including the real midpoint.
            q = tuple((x.numerator - x.denominator * r) * x.denominator for r in R)
            if not local_square(prod(q), p):
                continue
            if not independent(hilbert_row(q, p, probe), span):
                continue
            keep.append((x, hilbert_row(q, p, self.Z)))
            if len(keep) == len(probe):
                break
        self.witness[p, d] = keep
        return tuple(v for _, v in keep)

    def verify(self, D):
        # The column set includes exactly the fixed twist support plus
        # coefficient primes. Reject unsupported and nonsquarefree inputs.
        if not D or prod(p for p in TWIST if D % p == 0) != abs(D):
            raise ValueError("D outside the 65536 signed square classes")
        span = {}
        for i, s in enumerate(self.Z):
            p = s if i else 0
            if p and p not in self.bad and D % p:
                independent(1 << (2 * i), span)
                independent(2 << (2 * i), span)
            else:
                d = local_twist(D, p)
                assert local_square(D * d, p)
                for row in self.constraints(p, d):
                    independent(row, span)
        return self.width - len(span)


def source(path):
    with open(path, newline="") as src:
        (row,) = [r for r in csv.reader(src) if r and r[0] == "S3457"]
    assert (
        sha256(row[1].encode("ascii")).hexdigest()
        == "2cf488baf01757d7c5479ade65a901bdfd619fe01552b910977ea16e3a2c8584"
    )
    T = tuple(map(Q, row[1].split()))
    assert len(set(T)) == len(T) == 6 and 0 not in T and Q(5, 9) in T
    for a, b in combinations(T, 2):
        v = 1 + a * b
        assert (
            v >= 0
            and isqrt(v.numerator * v.denominator) ** 2 == v.numerator * v.denominator
        )
    for p in FORCED:
        C = [a.numerator * pow(a.denominator, -1, p) % p for a in T]
        sq = {r * r % p for r in range(p)}
        assert {x in sq for x in C if x} == {True, False}
        assert [x for x in range(p) if all((1 + a * x) % p in sq for a in C)] == [0]
    return (Q(0), *T)


def run(seeds, table, witnesses):
    assert set(TWIST) <= set(DIVISORS)
    assert all(p >= 2 and all(p % q for q in range(2, isqrt(p) + 1)) for p in DIVISORS)
    # Nonzero-rank control. On y^2=x(x-5)(x+5), P=(25/4,75/8)
    # has x(2P)=1681/144 of negative 3-adic valuation.
    C = Triple("012", (Q(0), Q(1), Q(-1)))
    x, y = Q(25, 4), Q(75, 8)
    assert y * y == x * (x * x - 25) and ((3 * x * x - 25) / (2 * y)) ** 2 - 2 * x == Q(
        1681, 144
    )
    assert C.verify(5) == 3
    for bad in (0, 4, 41):
        try:
            C.verify(bad)
        except ValueError:
            continue
        raise ArithmeticError("invalid input accepted")
    T = source(seeds)
    expected = {1, -1}
    for p in TWIST:
        expected.update({p * d for d in expected})
    assert len(expected) == 65536
    with open(table, newline="") as src:
        rows = list(csv.DictReader(src))
    assert len(rows) == len(expected) and {int(r["D"]) for r in rows} == expected
    counts = Counter()
    models = {}
    print("S3457, all fifteen pairs and seven forcing primes checked")
    print("All 65536 signed square classes occur once", flush=True)
    for row in rows:
        code = row["I"]
        if code == "-":
            continue
        if code not in models:
            models[code] = Triple(code, T)
        D = int(row["D"])
        k = models[code].verify(D)
        assert k == 2, (code, D, k)
        counts[code] += 1
    assert sum(counts.values()) == 65505
    print(
        "Omitted classes for separate rank computation",
        len(rows) - sum(counts.values()),
    )
    print(
        "Kummer dimension bound 2 for",
        sum(counts.values()),
        "classes using",
        len(counts),
        "triples",
    )
    print("Counts by triple", sorted(counts.items()))
    cert = []
    for code, M in sorted(models.items()):
        for (p, d), cs in sorted(M.witness.items()):
            for x, row in cs:
                cert.append([code, p, d, str(x), hex(row)])
    print("Explicit local witnesses", len(cert))
    if witnesses:
        with open(witnesses, "w", newline="") as out:
            w = csv.writer(out, lineterminator="\n")
            w.writerow(["I", "p", "d", "x", "row"])
            w.writerows(cert)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("seeds")
    ap.add_argument("table")
    ap.add_argument("--witnesses")
    args = ap.parse_args()
    run(args.seeds, args.table, args.witnesses)
