"""Recompute both rank tables, using x and x+m² as the descent coordinates."""
import csv
from itertools import product
from math import gcd, isqrt
from pathlib import Path

TABLES = Path(__file__).resolve().parents[1] / 'obstruction'


def prime_divisors(x):
    p, divisors = 2, set()
    while p*p <= x:
        if x % p == 0:
            divisors.add(p)
            while x % p == 0:
                x //= p
        p += 1
    if x > 1:
        divisors.add(x)
    return divisors


def bits(x):
    # The low two bits give a group isomorphism from (Z/8Z)* to F_2².
    assert x
    v = 0
    while x % 2 == 0:
        x //= 2
        v += 1
    return 4*(v % 2) + {1: 0, 3: 1, 5: 2, 7: 3}[x % 8]


def local(m, n):
    # Probe 4x near the three roots, with no closest-root filter.
    # Eight distinct images suffice by the local index argument in README.md.
    roots = (0, -4*m*m, -4*n*n)
    seen = {0}  # The identity.
    for depth in range(70):
        for a, t in product(roots, range(1, 16, 2)):
            x = a+t*2**depth
            if x in roots:
                continue
            first, second, third = (bits(x-r) for r in roots)
            if first ^ second ^ third == 0:
                seen.add(first*8+second)
            if len(seen) == 8:
                return seen
    raise RuntimeError(f'Could not verify the local image for {m}/{n}')


def rank_bound(m, n):
    values = sorted({-1, 2} | prime_divisors(m) | prime_divisors(n)
                    | prime_divisors(m-n) | prime_divisors(m+n))
    size = len(values)
    rows = [1 << size]  # The second class, x+m², is positive.
    for j, p in enumerate(values):
        if p < 3:
            continue
        character = sum(1 << i for i, u in enumerate(values)
                        if pow(u, (p-1)//2, p) == p-1)
        if m % p == 0:
            # The separate class x+n² is trivial.
            rows.extend([(1 << j) | (1 << (j+size)), character | (character << size)])
        elif n % p == 0:
            # The separate class x+m² is trivial.
            rows.extend([1 << (j+size), character << size])
        else:
            # The colliding roots are -m² and -n². The separate root is 0.
            rows.append(1 << j)
            if p % 4 == 1:
                rows.append(character)
            else:
                d, v = m*m-n*n, 0
                while d % p == 0:
                    d //= p
                    v += 1
                rows.append((1 << (j+size)) | (character if v % 2 else 0))

    possible = local(m, n)
    basis, span = [], {0}
    for u in sorted(possible):
        if u not in span:
            basis.append(u)
            span |= {v ^ u for v in span}
    assert span == possible and len(basis) == 3
    # Three auxiliary variables express the local image in the chosen basis.
    images = [bits(u) << 3 for u in values] + [bits(u) for u in values] + basis
    for bit in (1, 2, 4, 8, 16, 32):
        rows.append(sum(1 << j for j, x in enumerate(images) if x & bit))

    dimension = len(images)
    for j in range(len(images)):
        pivot = next((x for x in rows if x & (1 << j)), 0)
        if pivot:
            rows = [(x ^ pivot if x & (1 << j) else x) for x in rows]
            dimension -= 1
    assert dimension >= 2
    return dimension-2


def square(z):
    return isqrt(z)**2 == z


def read(name):
    with (TABLES / name).open(encoding='ascii') as source:
        reader = csv.reader(source)
        next(reader)
        return [tuple(map(int, row)) for row in reader]


def check_shapes():
    shapes = []
    tested = 0
    for m in range(2, 101):
        for n in range(1, m):
            if gcd(m, n) != 1:
                continue
            tested += 1
            if rank_bound(m, n) == 0:
                both = square(m) and square(n)
                shapes.append((m, n, int(both), int(both and square(m+n))))
    assert read('shapes.csv') == shapes and tested == 3043
    assert len(shapes) == 1146 and sum(r[2] for r in shapes) == 19
    assert [r[:2] for r in shapes if r[3]] == [(16, 9)]
    assert rank_bound(4, 3) == 0
    print('All 3043 ratios checked. The 1146 exclusions, 19 square ratios and 16/9 agree.')


def check_symmetric():
    # For each denominator k², try all possible roots z of k² - numerator.
    # Decreasing z produces increasing numerators.
    rows = []
    for k in range(2, 6300):
        h = k*k
        for z in range(k-1, 0, -1):
            p = h-z*z
            if square(h+p) and gcd(p, h) == 1:
                m, n = h+p, h-p
                bound = rank_bound(m, n)
                rows.append((p, h, m, n, bound, int(bound == 0)))
        if len(rows) >= 1000:
            break
    rows = rows[:1000]
    assert len(rows) == 1000 and rows == read('symmetric.csv')
    assert sum(r[-1] for r in rows) == 136
    print('All 1000 symmetric rows agree, including 136 rank-zero certificates.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions.')
    check_shapes()
    check_symmetric()
