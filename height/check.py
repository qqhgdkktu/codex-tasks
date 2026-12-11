"""Cross-check the bounded census. Only Python 3.10+ and a C++17 compiler are needed."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent

# Table 1 at https://rstation.ai/problems/diophantine_septuple/papers/9
# The source uses strict inequalities. Our keys are the inclusive thresholds.
# Values are all-sign counts for sizes 2..6 and positive counts for 2..5.
REFERENCE = {
    9: ((311, 58, 0, 0, 0), (74, 6, 0, 0)),
    29: ((5717, 1432, 69, 0, 0), (1538, 235, 7, 0)),
    99: ((117353, 36296, 2801, 28, 0), (34304, 7245, 404, 4)),
    299: ((1721395, 534902, 38533, 380, 0), (514683, 113689, 6274, 49)),
    499: ((5710943, 1729952, 119219, 1182, 2), (1729172, 376596, 20239, 168)),
    999: ((29818997, 8553762, 513147, 4508, 2), (9089069, 1890965, 90107, 728)),
    1499: ((76597913, 21149734, 1182930, 9532, 10), (23499330, 4722097, 210859, 1584)),
    1999: ((150180957, 40063784, 2089849, 15780, 16), (46188859, 8979016, 375183, 2648)),
}


def height(x):
    return max(abs(x.numerator), x.denominator)


def compatible(x, y):
    w = 1 + x*y
    return w >= 0 and all(isqrt(a)**2 == a for a in (w.numerator, w.denominator))


def brute(h):
    """Enumerate both signs explicitly, testing every pair with Fraction."""
    domain = [Fraction(a, b) for a in range(-h, h+1) if a
              for b in range(1, h+1) if gcd(a, b) == 1]
    later = {x: set() for x in domain}
    for x, y in combinations(domain, 2):
        if compatible(x, y):
            later[x].add(y)

    def visit(prefix, choices):
        for x in choices:
            item = prefix | {x}
            yield item
            if len(item) < 7:
                yield from visit(item, choices & later[x])

    return set(visit(frozenset(), set(domain)))


def vertex_counts(h):
    # Positive reduced fractions on each square boundary k>=2 occur
    # twice per coprime numerator below k, by taking reciprocals.
    phi = list(range(h+1))
    for p in range(2, h+1):
        if phi[p] == p:
            for j in range(p, h+1, p):
                phi[j] -= phi[j]//p
    positive = 2*sum(phi)-1
    return 2*positive, positive


def parse(text, h, first):
    items = set()
    counts = {}
    seen_height = []
    for line in text.splitlines():
        kind, *fields = line.split()
        if kind == 'height':
            seen_height.append(int(fields[0]))
        elif kind == 'size':
            k, a, n, p, m = fields
            assert (a, p) == ('all', 'positive') and int(k) not in counts
            counts[int(k)] = (int(n), int(m))
        else:
            assert kind == 'tuple'
            k = int(fields[0])
            xs = frozenset(map(Fraction, fields[1:]))
            assert first <= k <= 7 and len(fields) == k+1 and len(xs) == k
            assert xs not in items and 0 not in xs and max(map(height, xs)) <= h
            assert all(compatible(x, y) for x, y in combinations(xs, 2))
            items.add(xs)
    assert seen_height == [h] and set(counts) == set(range(1, 8))
    assert counts[1] == vertex_counts(h)
    for k in range(first, 8):
        of_size = [xs for xs in items if len(xs) == k]
        assert counts[k] == (len(of_size), sum(min(xs) > 0 for xs in of_size))
    assert {frozenset(-x for x in xs) for xs in items} == items
    if h in REFERENCE:
        actual = (tuple(counts[k][0] for k in range(2, 7)),
                  tuple(counts[k][1] for k in range(2, 6)))
        assert actual == REFERENCE[h], (h, actual)
    return items, counts


def inspect_census(text):
    """Check all saved sextuples and rebuild every septuple from sextuple overlaps."""
    items, counts = parse(text, 5000, 6)
    six = {t for t in items if len(t) == 6}
    seven = {t for t in items if len(t) == 7}
    merged = set()
    almost = set()
    overlaps = Counter()
    for a, b in combinations(six, 2):
        overlaps[a & b] += 1
        if len(a & b) == 5:
            x, y = a ^ b
            (merged if compatible(x, y) else almost).add(a | b)
    assert merged == seven
    assert overlaps == Counter({frozenset(): 2554,
                                frozenset({Fraction(56, 45)}): 1,
                                frozenset({Fraction(-56, 45)}): 1})
    print('All 2556 sextuple intersections checked, maximum overlap 1')
    # Mixed-sign control from Dujella's survey, section 5.2.
    known = frozenset(map(Fraction, '15/14 -16/21 7/6 -1680/3481 -910/1083 624/847'.split()))
    assert known in six
    signs = Counter(min(sum(x < 0 for x in xs), sum(x > 0 for x in xs)) for xs in six)
    below = sorted(max(map(height, t)) for t in six if max(map(height, t)) < 2000)
    assert below == sorted([455, 1176, 1209, 1260, 1463, 1760, 1936, 1953]*2)
    assert counts[7] == (0, 0)
    # Paper 9, Theorems 2 and 3. Count bases outside both of those hypotheses.
    profiles = [sorted(map(height, t)) for t in six]
    outside = sum(row[3] >= 500 and row[4] >= 2000 for row in profiles)
    assert all(frozenset(-x for x in t) != t for t in six)
    assert outside % 2 == 0
    print(f'{outside//2} sextuples up to sign lie outside both small-subset thresholds of paper 9')
    print(f'H=5000 file: {len(six)} sextuples, {len(seven)} septuples, '
          f'{len(almost)} sets with exactly 20 squares')
    print('Sextuples by size of the smaller sign group:', dict(sorted(signs.items())))
    return six


def inspect_extensions(six):
    expected = {tuple(sorted(t)) for t in six if tuple(sorted(t)) <= tuple(sorted(-x for x in t))}
    rows = (ROOT / 'extensions-1e12.txt').read_text(encoding='ascii').splitlines()
    assert rows[-1] == f'height 1000000000000 bases_up_to_sign {len(expected)} extensions 0'
    for row in rows[:-1]:
        fields = row.split()
        assert fields[0] == 'base' and fields[7:] == ['extensions', '0']
        expected.remove(tuple(map(Fraction, fields[1:7])))
    assert not expected
    print('Extension file covers every sextuple up to sign')


def main():
    if not __debug__:
        raise SystemExit('Run without -O or PYTHONOPTIMIZE.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', action='store_true', help='check the full published table to H=1999')
    parser.add_argument('--replay', action='store_true', help='also rerun the H=5000 census and compare bytes')
    args = parser.parse_args()
    saved = (ROOT / 'census-5000.txt').read_text(encoding='ascii')
    inspect_extensions(inspect_census(saved))
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / 'search'
        subprocess.run([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                        str(ROOT / 'search.cpp'), '-o', str(exe)], check=True)

        def run(*params):
            return subprocess.check_output([exe, *map(str, params)], text=True)

        for h in (1, 2, 3, 5, 9, 12, 17, 25):
            test = run(h, 1, 100)
            assert test == run(h, 1), f'chunk discrepancy H={h}'
            xs, _ = parse(test, h, 1)
            assert xs == brute(h), f'brute force discrepancy H={h}'
            print(f'H={h}: all {len(xs)} sets equal direct Fraction search')
        for h in REFERENCE:
            if h > 499 and not args.reference:
                continue
            xs, _ = parse(run(h), h, 6)
            if h == 499:
                witness = frozenset(map(Fraction, '-455/288 -243/160 -56/45 136/405 77/160 50/81'.split()))
                assert witness in xs
            print(f'H={h}: reference row matches')
        if args.replay:
            assert run(5000, 6, 260_000_000) == saved
            print('H=5000: full census matches the saved file')


if __name__ == '__main__':
    main()
