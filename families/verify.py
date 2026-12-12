"""Verify the bounded nonexistence certificate for the Konavle family.

Run with Python 3.10+ and assertions enabled. No network or third-party code.
"""
import json
from itertools import product
from math import isqrt
from pathlib import Path

from arithmetic import BASIS, BOUNDARY, add, mul, linear, passes, check_basis, check_identities

FINAL_MODULUS = 240351519614380561620221595159598561376792031676810394160


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def reductions(p, multiple):
    assert is_prime(p) and p not in (2, 3, 5, 13, 43)
    points = [(x % p, y % p) for x, y in BASIS]
    assert all(mul(A, multiple, p) is None for A in points)
    return points


def initial_mask(p, M, q):
    """For one prime, return a function giving the bit mask of all good lifts."""
    points = reductions(p, M*q)
    # Adjoin each generator to the preceding subgroup. Store all coordinates
    # and the first relation returning to the preceding subgroup.
    table = {None: (0, 0, 0)}
    relations = []
    for j, A in enumerate(points):
        X, k = A, 1
        while X not in table:
            X = add(X, A, p)
            k += 1
        relations.append((k, *table[X]))
        previous = list(table.items())
        V = None
        for i in range(1, k):
            V = add(V, A, p)
            for S, coord in previous:
                table[add(S, V, p)] = coord[:j] + (i,) + coord[j+1:]
    (a, _, _, _), (b, h, _, _), (c, f, g, _) = relations
    assert len(table) == a*b*c

    def index(i, j, k):
        # cR = fP + gQ, bQ = hP, aP = O.
        quotient, k = divmod(k, c)
        carry, j = divmod(j + quotient*g, b)
        i = (i + quotient*f + carry*h) % a
        return (i*b + j)*c + k

    # Check every transition against the elliptic group law.
    good = [False]*len(table)
    for X, (i, j, k) in table.items():
        here = index(i, j, k)
        assert here == (i*b+j)*c+k
        assert index(i+1, j, k) == index(*table[add(X, points[0], p)])
        assert index(i, j+1, k) == index(*table[add(X, points[1], p)])
        assert index(i, j, k+1) == index(*table[add(X, points[2], p)])
        good[here] = passes(X, p)

    shifts = [(i*M, j*M, k*M) for i, j, k in product(range(q), repeat=3)]
    cached = [None]*len(table)

    def mask(x, y, z):
        key = index(x, y, z)
        if cached[key] is None:
            cached[key] = sum(1 << bit for bit, (i, j, k) in enumerate(shifts)
                              if good[index(x+i, y+j, z+k)])
        return cached[key]

    return mask


def initial_sieve(steps):
    M, classes = 1, [(0, 0, 0)]
    for q, primes in steps:
        assert is_prime(q)
        masks = [initial_mask(p, M, q) for p in primes]
        next_classes = []
        all_lifts = (1 << (q**3))-1
        for x, y, z in classes:
            left = all_lifts
            for mask in masks:
                left &= mask(x, y, z)
                if not left:
                    break
            while left:
                bit = (left & -left).bit_length()-1
                i, r = divmod(bit, q*q)
                j, k = divmod(r, q)
                next_classes.append((x + M*i, y + M*j, z + M*k))
                left &= left-1
        M, classes = M*q, next_classes
        assert all(tuple(x % M for x in t) in classes for t in BOUNDARY)
        print(f"Initial M={M}: {len(classes)} classes from {len(primes)} new primes.")
    assert M == 110880 and len(classes) == 24
    M //= 2
    projected = {tuple((x + M//2) % M - M//2 for x in v) for v in classes}
    assert projected == set(BOUNDARY)
    print(f"Projected to M={M}: exactly 8 boundary classes.")
    return M


def line_masks(p, M, q):
    """Compress an entire q^3 grid using the cyclic q-subgroup at p."""
    A, B, U = [mul(X, M, p) for X in reductions(p, M*q)]
    steps = []
    V = None
    for _ in range(q):
        steps.append(V)
        V = add(V, U, p)
    assert V is None and len(set(steps)) == q
    a, b = steps.index(A), steps.index(B)
    full = (1 << q)-1

    def rotated(t):
        point = linear(t, p)
        good = sum(1 << j for j, J in enumerate(steps) if passes(add(point, J, p), p))
        assert good & 1  # t itself survives.
        doubled = good | (good << q)
        return [(doubled >> shift) & full for shift in range(q)]

    return a, b, rotated


def lift(M, q, primes):
    assert is_prime(q)
    data = [line_masks(p, M, q) for p in primes]
    full = (1 << q)-1
    for t in BOUNDARY:
        local = [(a, b, masks(t)) for a, b, masks in data]
        for x in range(q):
            for y in range(q):
                left = full
                for a, b, rows in local:
                    left &= rows[(a*x + b*y) % q]
                    if not left:
                        break
                # A line with x=y=0 retains just the bit z=0. All others are empty.
                assert left == int(x == y == 0), (M, q, t, x, y, left)
    print(f"Lift q={q}: 8 classes, {len(primes)} new primes.")
    return M*q


def verify():
    if not __debug__:
        raise SystemExit("Re-run without -O. This verifier needs Python assertions.")
    check_basis()
    check_identities()
    cert = json.loads(Path(__file__).with_name("primes.json").read_text(encoding="utf-8"))
    used = [p for phases in cert.values() for _, primes in phases for p in primes]
    assert len(set(used)) == len(used) == 736
    M = initial_sieve(cert["initial"])
    for q, primes in cert["extension"]:
        M = lift(M, q, primes)
    assert M == FINAL_MODULUS
    # log2 H >= ((M-2)^2 - 38)/4. Also 2^4 > 10, and
    # H(x_2) >= H(u)^4 / 12288. All thresholds below are exact integers.
    assert (M-2)**2 - 38 > 16 * 10**111
    assert 4*10**111 - 5 > 10**111
    print(f"Verified {len(used)} primes. M={M}")
    print("Initial certificate only. In the Konavle family a genuine septuple requires")
    print("both H(u) and H(x_2) greater than 10^(10^111).")
    print("Run python3 families/dyadic.py for the six additional steps in the second edition.")


if __name__ == "__main__":
    verify()
