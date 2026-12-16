"""Find local obstructions for all 448 coordinate sections over the quartic fields.

Usage: python3 -B sections16.py octic.json multipliers.json [task-root] [--list]
Columns in the optional listing are m, j, i, sign, omitted coordinate, prime,
root of k modulo p, and root of the unit part of d^2 a modulo p, where d is
the common denominator of a in the power basis of the quadratic field K.
"""

import argparse
from functools import lru_cache
from math import isqrt
from pathlib import Path

from check32 import add, clear, extend, octic_cases, pair, read, scale

N = 52
PRIMES = tuple(
    p for p in range(3, 420, 2) if all(p % v for v in range(2, isqrt(p) + 1))
)


def roots(x, p, n):
    """Lift every nonzero root, one base-p digit at a time."""
    for r in range(1, p):
        if (r * r - x) % p:
            continue
        y, t = r, p
        for _ in range(1, n):
            y += ((x - y * y) // t * pow(2 * r, -1, p) % p) * t
            t *= p
        assert (y * y - x) % t == 0
        yield y


def unit(x, p):
    assert x
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v, x % p


def local_class(numer, denom, p):
    if not numer:
        return None
    a, r = unit(numer, p)
    b, s = unit(denom, p)
    return (a - b) % 2, r * pow(s, -1, p) % p


@lru_cache(None)
def places(k, radi, p):
    """Return certified embeddings F -> Q_p with enough digits for this test."""
    out = []
    for R in roots(k, p, 2 * N):
        (A,), d = clear(radi[0])
        delta = d * (A[0] + A[1] * R) % p ** (2 * N)
        if not delta:
            continue
        v, _ = unit(delta, p)
        if v % 2 or v >= N:
            continue
        classes = []
        for r in radi[1:]:
            ((x, y),), den = clear(r)
            classes.append(local_class((x + y * R) % p**N, den, p))
        if None in classes:
            continue
        # At precision 2N the loss of v digits still leaves N digits of the unit.
        for S in roots(delta // p**v, p, N):
            out.append((R, S, S * p ** (v // 2), d, classes))
    return out


def sections(k, radi, i, C):
    """Diagonal (1,-r,-C,brC), using the multiplicity-two valuation parity."""
    (((x, y), (q, s)),), den = clear(C)
    found = {}
    for p in PRIMES:
        for R, S, B, d, classes in places(k, radi, p):
            num = (d * (x + y * R) + B * (q + s * R)) % p**N
            value = local_class(num, den * d, p)
            if value is None:
                continue
            c, u = value
            a, v = classes[i - 1]
            b, w = classes[0]
            diag = [(0, 1), (a, -v), (c, -u), ((a + b + c) % 2, u * v * w)]
            for omit in range(4):
                left = diag[:omit] + diag[omit + 1 :]
                parity = sum(h for h, _ in left) // 2
                repeated = [t for h, t in left if h == parity]
                if (
                    len(repeated) == 2
                    and pow(-repeated[0] * repeated[1], (p - 1) // 2, p) == p - 1
                ):
                    found.setdefault(omit, (p, R % p, S % p))
        if len(found) == 4:
            return [found[i] for i in range(4)]
    raise AssertionError(("unverified sections", set(range(4)) - set(found)))


def run(root, octic, multipliers, listing=False):
    values = read(multipliers)
    total, largest = 0, 0
    for k, radi, m, j, _, lifts in octic_cases(root, octic):
        K, _ = extend(lambda x, y: x * y, k)
        F, _ = extend(K, radi[0])
        z = tuple(map(pair, values[f"{m}-{j}-1"]))
        for i in (2, 3):
            for sign in (-1, 1):
                C = scale(F(z, add(lifts[1][0], scale(lifts[i][0], sign))), 2)
                for name, row in zip("XYZW", sections(k, tuple(radi), i, C)):
                    total += 1
                    largest = max(largest, row[0])
                    if listing:
                        print(m, j, i, sign, name, *row)
    assert total == 448
    print(
        f"112 quartic-field quadrics, {total} obstructed sections, largest prime {largest}"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("octic", type=Path)
    parser.add_argument("multipliers", type=Path)
    parser.add_argument(
        "root", type=Path, nargs="?", default=Path(__file__).resolve().parents[1]
    )
    parser.add_argument("--list", action="store_true")
    args = parser.parse_args()
    run(args.root.resolve(), args.octic, args.multipliers, args.list)
