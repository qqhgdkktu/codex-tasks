"""Feed each of the 36 sign classes to the independent C++ extension check."""
from fractions import Fraction
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def main():
    if not __debug__ or len(sys.argv) != 2:
        sys.exit('Run python3 independent/extensions.py build/direct-extensions with assertions enabled.')
    rows = (ROOT / 'height' / 'census-5000.txt').read_text(encoding='ascii').splitlines()
    signed = {tuple(sorted(map(Fraction, r.split()[2:]))) for r in rows if r.startswith('tuple 6 ')}
    assert len(signed) == 72
    bases = []
    for row in sorted(signed):
        opposite = tuple(-x for x in reversed(row))
        assert opposite in signed and opposite != row
        if row < opposite:
            bases.append(row)
    assert len(bases) == 36
    tasks = [(base, 10**12, None) for base in bases]
    for base in bases:
        for i, x in enumerate(base):
            tasks.append((base[:i]+base[i+1:], 5000, x))
    lines = []
    for base, bound, _ in tasks:
        pairs = ' '.join(f'{x.numerator} {x.denominator}' for x in base)
        lines.append(f'{len(base)} {bound} {pairs}')
    result = subprocess.run([Path(sys.argv[1]).resolve()], input='\n'.join(lines)+'\n',
                            text=True, stdout=subprocess.PIPE, check=True)
    total = [0, 0, 0]
    for (base, bound, target), line in zip(tasks, result.stdout.splitlines(), strict=True):
        d, t, n, *found = line.split()
        if target is None:
            assert not found, (base, found)
            total = [x+int(y) for x, y in zip(total, (d, t, n))]
        else:
            assert target in map(Fraction, found), (base, target)
    print(f'36 bases, no extensions through height 10^12. Counts (d, t, n) = {total}.')
    print('All 216 deleted entries recovered in the height-5000 control.')


if __name__ == '__main__':
    main()
