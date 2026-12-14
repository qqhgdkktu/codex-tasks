"""Upper bounds for a local numerator test. Uses only Python's standard library."""

from math import comb, isqrt

if not __debug__:
    raise SystemExit("Assertions required")


def prime(p):
    return p > 1 and all(p % j for j in range(2, isqrt(p) + 1))


def possible(p, k):
    h = isqrt(4 * p)
    elliptic = h - ((h - p - 1) % 4)
    assert elliptic <= h < elliptic + 4 and (p + 1 - elliptic) % 4 == 0
    e = comb(k, 3) + comb(k, 4)
    g = comb(k, 5) + comb(k, 6)
    return p + 1 - (1 << k) <= e * elliptic + 2 * g * h


# For p >= 9730, (p-63)^2 - 98^2 p = p(p-9730)+3969 > 0.
assert 2 * 63 + 98**2 == 9730 and 63**2 == 3969
primes = [p for p in range(3, 9730, 2) if prime(p)]
bounds = [max(p for p in primes if possible(p, k)) for k in range(2, 7)]
assert bounds == [3, 13, 107, 1187, 9643]
print("Necessary upper bounds for 2 to 6 distinct nonzero residues", bounds)
assert (-55 * pow(36, -1, 7)) % 7 == 1 and 3**2 % 7 == 2
print("The anchor -55/36 supplies a nonzero test residue at 7")
