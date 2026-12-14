"""Cross-check SPLIT.md without factoring any element of Z[sqrt(2)]."""

from collections import Counter
from math import isqrt


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def reduced(p):
    # For T + S sqrt(2) positive of norm -p^2 choose its translate in
    # (p/(1+sqrt(2)), p*(1+sqrt(2))]. This means S <= p, |T| <= S,
    # with the lower endpoint (-p,p) omitted. Also 2*S^2 >= p^2.
    for s in range(isqrt(p*p // 2) + 1, p + 1):
        t = isqrt(2*s*s - p*p)
        if t*t == 2*s*s - p*p:
            yield t, s
            if s != p:
                yield -t, s


def hit(p, t, s):
    modulus = p*p - 1
    # The other replay uses the full pair. Here only successive S values
    # are kept. S_(j+2) = 6 S_(j+1) - S_j, and T^2 = 2 S^2 - p^2.
    first = (s % modulus, (2*t + 3*s) % modulus)
    a, b = first
    while True:
        if a*a % modulus == 1:
            return True
        a, b = b, (6*b - a) % modulus
        if (a, b) == first:
            return False


def census():
    counts = Counter()
    for p in range(7, 2001, 2):
        if p % 8 not in (1, 7) or any(p % d == 0 for d in range(3, isqrt(p)+1, 2)):
            continue
        hits = [hit(p, t, s) for t, s in reduced(p) if s % p]
        require(len(hits) == 2 and hits[0] == hits[1], ("conjugate seeds", p))
        counts[p % 8, not hits[0]] += 1
    require(counts == {(1, True): 25, (1, False): 43,
                       (7, True): 33, (7, False): 45}, counts)
    print("Reduced seeds: 58 of 146 split primes force divisibility.")


def triangular(n):
    k = (isqrt(8*n+1)-1) // 2
    return k*(k+1)//2 == n


def raw_entries():
    bound = 50_000
    total = 0
    for p in range(3, 200, 2):
        n = (p*p - 1) // 8
        direct = {x for x in range(1, bound+1)
                  if triangular(n*x+n) and triangular(2*n*x+n)}
        by_orbits = set()
        for t, s in reduced(p):
            # For these representatives S increases on forward steps.
            # Backward steps are accounted for by changing the sign of T.
            while s*s <= (p*p-1)*bound + p*p:
                x, rem = divmod(s*s - p*p, p*p - 1)
                if x > 0 and not rem:
                    by_orbits.add(x)
                t, s = 3*t+4*s, 2*t+3*s
        require(direct == by_orbits, ("entries", p, direct, by_orbits))
        total += len(direct)
    require(total == 27, total)
    print("4,950,000 direct entry tests agree with the Pell lists (27 hits).")


def fibers():
    for q, t, ell in [(79, 9, 3), (103, 38, 3), (241, 22, 3),
                      (607, 194, 3), (601, 222, 5)]:
        counts = Counter()
        for a in range(q):
            for b in range(q):
                norm = (a*a - 2*b*b) % q
                if norm:
                    ratio = (a + t*b) * pow(a - t*b, -1, q) % q
                    counts[norm, pow(ratio, (q-1)//ell, q)] += 1
        require(len(counts) == (q-1)*ell and
                set(counts.values()) == {(q-1)//ell}, ("fibers", q))
    print("All five finite norm and character maps have equal fibers.")


if __name__ == "__main__":
    census()
    raw_entries()
    fibers()
