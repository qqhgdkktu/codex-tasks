"""Independent finite and positive controls for the extension sieve."""
from fractions import Fraction
from itertools import combinations
from math import gcd
from pathlib import Path

from check import compatible
from extend import extensions, signed_bases


def main():
    if not __debug__:
        raise SystemExit('Run without -O or PYTHONOPTIMIZE.')
    bound = 60
    domain = {Fraction(a, b) for a in range(-bound, bound+1) if a
              for b in range(1, bound+1) if gcd(a, b) == 1}
    seeds = set()
    for row in ('1 -1 24/25 -24/25', '1 3 8 120', '15/14 -16/21 7/6',
                '2/9 -7/12 11/16', '1/8 4/49 -12/121', '9/16 25/36 -49/64'):
        xs = tuple(map(Fraction, row.split()))
        for k in range(1, len(xs)+1):
            seeds.update(combinations(xs, k))
    for xs in sorted(seeds):
        expected = {y for y in domain.difference(xs) if all(compatible(x, y) for x in xs)}
        actual = list(extensions(xs, bound))
        assert set(actual) == expected and len(actual) == len(expected), (xs, actual, expected)
    print(f'{len(seeds)} seeds: all extensions through H={bound} match direct Fraction search')
    # Gibbs example on https://dujella.github.io/ratio.html, section 5.2.
    core = tuple(map(Fraction, '243/560 1147/5040 1100/63 7820/567 95/112'.split()))
    first, second = Fraction(196, 45), Fraction(38269, 6480)
    assert {first, second} <= set(extensions(core, 38269))
    assert second not in set(extensions(core, 38268))
    assert not compatible(first, second)
    print('Both Gibbs extensions recovered, including the boundary at H=38269')
    # Rathbun example in the same section. Exercise the large-height sieve.
    high = tuple(Fraction(a, b*b) for a, b in (
        (3, 2), (-12, 5), (-127500, 389), (-2093, 50), (72512, 265), (-271859133, 27970)))
    assert all(compatible(x, y) for x, y in combinations(high, 2))
    assert high[-1] in set(extensions(high[:-1], 782_320_900))
    assert high[-1] not in set(extensions(high[:-1], 782_320_899))
    print('Rathbun extension recovered at H=782320900 and excluded one step below')
    total = 0
    for xs in signed_bases(Path(__file__).with_name('census-5000.txt')):
        for i, x in enumerate(xs):
            others = xs[:i] + xs[i+1:]
            assert x in set(extensions(others, 5000)), (xs, i)
            total += 1
    assert total
    print(f'{total} missing entries recovered from the census sextuples up to sign')


if __name__ == '__main__':
    main()
