"""Drive the direct three-coordinate sweep and compare the entire trace."""
import json
from math import isqrt, prod
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
INITIAL_COUNTS = (8, 64, 512, 7400, 88898, 140688, 37724, 1232, 72, 24)
BOUNDARY = (
    (-1, -1, -1), (-1, -1, 0), (-1, -1, 1), (-1, 0, 0),
    (0, -1, 1), (0, 0, 0), (0, 0, 1), (0, 0, 2),
)
M = 240351519614380561620221595159598561376792031676810394160


def main():
    if not __debug__ or len(sys.argv) != 2:
        sys.exit("Run python3 independent/grid.py build/direct-grid with assertions enabled.")
    with (ROOT / 'families' / 'primes.json').open() as source:
        data = json.load(source)
    first, last = data['initial'], data['extension']
    assert [q for q, _ in first] == [2, 2, 2, 3, 5, 7, 2, 3, 2, 11]
    assert [q for q, _ in last] == [
        q for q in range(13, 140) if all(q % k for k in range(2, isqrt(q) + 1))
    ]
    assert prod(q for q, _ in first + last) // 2 == M
    assert (M - 2)**2 - 38 > 16 * 10**111
    lines = []
    for q, primes in first + [(-1, [])] + last:
        assert all(type(p) is int and 5 < p <= 65536 for p in primes)
        lines.append(' '.join(map(str, [q, len(primes), *primes])))
    result = subprocess.run([Path(sys.argv[1]).resolve()], input='\n'.join(lines) + '\n',
                            text=True, stdout=subprocess.PIPE, check=True)
    expected = []
    m = 1
    for (q, _), count in zip(first, INITIAL_COUNTS, strict=True):
        m *= q
        expected.append(f'initial {m} {count}')
    expected.extend(f'base {i} {j} {k}' for i, j, k in BOUNDARY)
    expected.extend(f'extension {q} {8*q**3}' for q, _ in last)
    expected.append('primes 736')
    assert result.stdout.splitlines() == expected, result.stdout
    print(result.stdout, end='')
    print(f'Checked {sum(8*q**3 for q, _ in last)} second-phase lifts. M = {M}')


if __name__ == '__main__':
    main()
