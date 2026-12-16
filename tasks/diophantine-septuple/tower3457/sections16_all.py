"""Find local obstructions for all 1,344 coordinate sections over the quartic fields.

Usage: python3 -B sections16_all.py octic.json multipliers.json [task-root] [--list]
Columns in the optional listing are m, j, pivot, index, sign, omitted coordinate, prime,
root of k modulo p, and root of the unit part of d^2 a modulo p, where d is
the common denominator of a in the power basis of the quadratic field K.
A zero in the last column denotes a nonsplit place handled by projection.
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
    # At a nonsplit place of F/K use the projection formula. Omitting X or Y
    # tests the character of br and omitting Z or W tests that of r. Factors
    # in K vanish modulo squares after taking their norm from F to K.
    K, _ = extend(lambda x, y: x * y, k)
    F, nf = extend(K, radi[0])
    h = nf(C)
    br = K(radi[1], radi[i])
    for p in PRIMES:
        for R in roots(k, p, 3 * N):

            def char(value):
                ((x, y),), m = clear(value)
                return local_class((x + y * R) % p ** (3 * N), m, p)

            ac = char(radi[0])
            hc = char(h)
            if not ac or not hc or (not ac[0] and pow(ac[1], (p - 1) // 2, p) == 1):
                continue
            e, u = hc
            for omit in set(range(4)) - set(found):
                rc = char(br if omit < 2 else radi[i])
                if rc is None:
                    continue
                f, v = rc
                if pow((-1) ** (e * f) * u**f * v**e, (p - 1) // 2, p) == p - 1:
                    found[omit] = (p, R % p, 0)
        if len(found) == 4:
            return [found[i] for i in range(4)]
    raise AssertionError(("unverified sections", set(range(4)) - set(found)))


def run(root, octic, multipliers, listing=False):
    values = read(multipliers)
    total, largest, projected = 0, 0, 0
    for k, radi, m, j, _, lifts in octic_cases(root, octic):
        K, _ = extend(lambda x, y: x * y, k)
        F, _ = extend(K, radi[0])
        for pivot in (1, 2, 3):
            seq = [0, pivot] + [v for v in (1, 2, 3) if v != pivot]
            rad = tuple(radi[v] for v in seq)
            z = tuple(map(pair, values[f"{m}-{j}-{pivot}"]))
            for i in (2, 3):
                for sign in (-1, 1):
                    C = scale(
                        F(z, add(lifts[pivot][0], scale(lifts[seq[i]][0], sign))), 2
                    )
                    for name, row in zip("XYZW", sections(k, rad, i, C)):
                        total += 1
                        largest = max(largest, row[0])
                        projected += int(row[2] == 0)
                        if listing:
                            print(m, j, pivot, seq[i], sign, name, *row)
    assert total == 1344
    print(
        f"336 quartic-field quadrics, {total} obstructed sections, "
        f"{projected} by projection, largest prime {largest}"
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
