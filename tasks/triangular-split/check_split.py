"""Replay the finite certificates of SPLIT.md, including full Pell cycles."""

from itertools import product
from math import isqrt, prod


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def prime(r):
    return r > 1 and all(r % d for d in range(2, isqrt(r) + 1))


def character_row(q, t, ell, factors, p):
    require(prime(q) and (q - 1) % ell == 0 and p*p % q == 1, (q, ell, p))
    require(t*t % q == 2, (q, t))
    power = (q - 1) // ell
    require(pow(1 + t, power, q) == 1, ("unit", q))
    return tuple(pow((a + b*t) * pow(a - b*t, -1, q), power, q)
                 for _, a, b in factors)


def full_rank(rows, ell, size):
    # Work in the roots of unity directly. No discrete logarithms are needed.
    for e in product(range(ell), repeat=size):
        if any(e) and all(prod(pow(z, i, q) for z, i in zip(row, e)) % q == 1
                          for q, row in rows):
            return False
    return True


def orbit_hits(t, s, q):
    """Does a translate have both coefficients squaring to one modulo q?"""
    start = (t % q, s % q)
    t, s = start
    while True:
        if t*t % q == s*s % q == 1:
            return True
        t, s = (3*t + 4*s) % q, (2*t + 3*s) % q
        if (t, s) == start:  # multiplication by 3 + 2 sqrt(2) is invertible
            return False


def check(m, h, inert, factors, ell, witnesses):
    """Each factor (r,a,b) represents a+b sqrt(2) of norm r in m."""
    primes = [r for r, _, _ in factors]
    require(inert == 1 or (prime(inert) and inert % 8 in (3, 5)), "inert")
    require(m == inert * prod(primes) and len(set(primes)) == len(primes), m)
    require(prime(ell) and ell > max(2, h), ell)
    for r, a, b in factors:
        require(prime(r) and r % 8 in (1, 7) and a*a - 2*b*b == r and a > 0, r)
    p = m**h
    rows = []
    for q, t, expected in witnesses:
        row = character_row(q, t, ell, factors, p)
        require(row == expected, (q, row))
        require(character_row(q, -t, ell, factors, p) ==
                tuple(pow(z, -1, q) for z in row), ("conjugation", q))
        rows.append((q, row))
    require(full_rank(rows, ell, len(factors)), ("rank", m))
    if len(factors) == 2:
        for single in rows:
            require(not full_rank([single], ell, 2), "one row cannot suffice")

    # Second calculation, with no characters. Start from the norm -1 unit
    # times the inert part and multiply out every allocation of split factors.
    count = 0
    for e in product(range(-h, h+1), repeat=len(factors)):
        t = s = inert**h
        for (_, a, b), i in zip(factors, e):
            for u, times in ((b, h+i), (-b, h-i)):
                for _ in range(times):
                    t, s = a*t + 2*u*s, u*t + a*s
        require(t*t - 2*s*s == -p*p, ("norm", m, e))
        require((t % p == s % p == 0) == (not any(e)), ("balance", m, e))
        hits = [orbit_hits(t, s, q) for q, _ in rows]
        require(all(hits) == (not any(e)), ("unit cycles", m, e))
        count += int(any(e))
    print(f"p={m}^{h}, ell={ell}: {count} unbalanced orbits excluded")
    return count


def prime_census(limit):
    """Decide (1) for split primes up to the limit by full periods."""
    auxiliary = []
    for q in range(7, limit + 2, 6):
        if prime(q) and q % 8 in (1, 7):
            t = next(v for v in range(q) if v*v % q == 2)
            if pow(t+1, (q-1)//3, q) == 1:
                auxiliary.append((q, t))

    counts = {1: [0, 0, 0], 7: [0, 0, 0]}
    for p in range(7, limit + 1, 2):
        if p % 8 not in counts or not prime(p):
            continue
        for b in range(1, p + 1):
            a = isqrt(p + 2*b*b)
            if a*a - 2*b*b == p:
                break
        else:
            raise ArithmeticError(("missing generator", p))

        # epsilon * (a + b sqrt(2))^2 represents one unbalanced orbit.
        # Its conjugate, up to a unit, represents the only other one.
        u, v = a*a + 2*b*b, 2*a*b
        t, s = u + 2*v, u + v
        modulus = p*p - 1
        require(t*t - 2*s*s == -p*p and s % p, ("seed", p))
        forced = not orbit_hits(t, s, modulus)
        cubic = any(character_row(q, root, 3, [(p, a, b)], p) != (1,)
                    for q, root in auxiliary if modulus % q == 0)
        require(not cubic or forced, ("false positive", p))
        row = counts[p % 8]
        row[0] += 1
        row[1] += int(forced)
        row[2] += int(cubic)
    print("Split primes by class [total, divisibility, cubic certificate]:", counts)
    return counts


def main():
    a = [(617, 25, 2)]
    w = [(103, 38, (56,))]
    counts = [
        check(617, 1, 1, a, 3, w),
        check(631, 1, 1, [(631, 27, 7)], 3, [(79, 9, (23,))]),
        check(205, 1, 5, [(41, 7, 2)], 3, [(103, 38, (46,))]),
        check(32777, 1, 1, [(73, 9, 2), (449, 29, 14)], 3,
              [(241, 22, (15, 225)), (607, 194, (1, 210))]),
        check(617, 2, 1, a, 3, w),
        check(1201, 4, 1, [(1201, 43, 18)], 5, [(601, 222, (432,))]),
    ]
    require(sum(counts) == 26, counts)
    for p, x in [(7, 5), (17, 322)]:
        n = (p*p - 1) // 8
        require(len({n, 2*n, x}) == 3 and x % (p*p), "exceptional entry")
        for value in (2*n*n + n, n*x + n, 2*n*x + n):
            require(isqrt(8*value + 1)**2 == 8*value + 1, ("triple", p, x))
    require(prime_census(2000) == {1: [68, 25, 2], 7: [78, 33, 5]}, "census")
    print("Six certificates, 26 excluded orbits, two exceptional triples.")


if __name__ == "__main__":
    main()
