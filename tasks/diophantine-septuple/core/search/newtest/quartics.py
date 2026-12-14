"""Lower bounds from the five quartic subcovers of the five-square curve.
Use python3 quartics.py bank.csv quartics.jsonl to verify, or --generate
in place of the second path to create the certificate on stdout.
"""

import csv
import hashlib
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, prod
from pathlib import Path

from calibration import DIGEST, rt, sq


def bases(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == DIGEST
    with path.open(newline="") as f:
        for record in csv.DictReader(f):
            v = tuple(map(Q, record["entries_sorted"].split()))
            assert len(v) == len(set(v)) == 7 and 0 not in v
            (failed,) = [(x, y) for x, y in combinations(v, 2) if not sq(1 + x * y)]
            B = tuple(x for x in v if x not in failed)
            yield record["id"], B, (Q(0),) + failed


def model(S, T):
    assert len(S) == 4 and len(T) == 4
    a = S[-1]
    c = prod(1 - b / a for b in S[:-1])
    d = [c * b / (a - b) for b in S[:-1]]
    pts = []
    for x in T:
        t = 1 / (1 + a * x)
        pts.append((c * t, c * t * t * prod(rt(1 + b * x) for b in S)))
    assert len(set(d)) == 3
    assert all(y and y * y == prod(x + b for b in d) for x, y in pts)
    return d, pts


def prime(p):
    return p >= 5 and all(p % q for q in range(2, isqrt(p) + 1))


def reduction(d, pts, p):
    assert prime(p)

    def red(x):
        return x.numerator * pow(x.denominator, -1, p) % p

    if any(v.denominator % p == 0 for v in d + [w for z in pts for w in z]):
        return None
    d = list(map(red, d))
    if len(set(d)) < 3:
        return None
    a, b, c = d
    count = [0] * p
    for z in range(p):
        count[z * z % p] += 1
    n = 1 + sum(count[(x + a) * (x + b) * (x + c) % p] for x in range(p))
    if n % 3 or not n % 9:
        return n, None

    def add(P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x, y = P
        u, v = Q
        if u == x:
            if (v + y) % p == 0:
                return None
            m = (
                ((x + a) * (x + b) + (x + a) * (x + c) + (x + b) * (x + c))
                * pow(2 * y, -1, p)
                % p
            )
        else:
            m = (v - y) * pow(u - x, -1, p) % p
        z = (m * m - a - b - c - x - u) % p
        return z, (m * (x - z) - y) % p

    row = []
    for x, y in pts:
        x, y = red(x), red(y)
        assert not (y * y - (x + a) * (x + b) * (x + c)) % p
        P = None
        for bit in bin(n // 3)[2:]:
            P = add(P, P)
            if bit == "1":
                P = add(P, (x, y))
        if P is None:
            row.append(0)
        else:
            assert add(P, P) == (P[0], p - P[1])
            row.append(1 if 2 * P[1] < p else -1)
    return n, row


def independent(rows):
    if not rows:
        return True
    assert all(len(row) == 4 for row in rows)
    # Row elimination in F_3.
    a = [list(r) for r in rows]
    k = 0
    for j in range(4):
        pivot = next((i for i in range(k, len(a)) if a[i][j] % 3), None)
        if pivot is None:
            continue
        a[k], a[pivot] = a[pivot], a[k]
        inv = pow(a[k][j], -1, 3)
        for i in range(k + 1, len(a)):
            a[i] = [(b - a[i][j] * inv * c) % 3 for b, c in zip(a[i], a[k])]
        k += 1
    return k == len(rows)


def certificate(S, T):
    d, pts = model(S, T)
    rows = []
    tors = None
    for p in PRIMES:
        z = reduction(d, pts, p)
        if z is None:
            continue
        n, r = z
        if n % 3 and tors is None:
            tors = [p, n]
        if len(rows) < 4 and r and independent([q[2] for q in rows] + [r]):
            rows.append([p, n, r])
        if len(rows) == 4 and tors:
            break
    assert tors
    return [tors, rows]


def verify(S, T, cert):
    d, pts = model(S, T)
    (p, n), rows = cert
    assert n % 3 and reduction(d, pts, p) == (n, None)
    for p, n, r in rows:
        assert n % 3 == 0 and n % 9 and r and reduction(d, pts, p) == (n, r)
    assert independent([q[2] for q in rows])
    return len(rows)


PRIMES = [p for p in range(5, 500) if prime(p)]


def models(B, T):
    for S in combinations(B, 4):
        (b,) = set(B) - set(S)
        yield S, T + (b,)


def replay(path, action):
    bank = list(bases(path))
    assert len(bank) == len({t[0] for t in bank}) == 92
    if str(action) == "--generate":
        for name, B, T in bank:
            print(
                json.dumps(
                    [name, [certificate(S, Z) for S, Z in models(B, T)]],
                    separators=(",", ":"),
                ),
                flush=True,
            )
        return
    certs = list(map(json.loads, Path(action).read_text().splitlines()))
    assert len(certs) == len(bank)
    histogram = Counter()
    result = {}
    for (name, B, T), (label, cert) in zip(bank, certs):
        assert label == name and len(cert) == 5
        ranks = [verify(S, Z, C) for (S, Z), C in zip(models(B, T), cert)]
        histogram.update(ranks)
        result[name] = ranks
    print("Quartic lower bounds", dict(sorted(histogram.items())))
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    replay(Path(sys.argv[1]), sys.argv[2])
