"""Check the ramified denominator term against actual local uniformizers."""

import sys
from contextlib import chdir
from pathlib import Path

from sage.all import ZZ, PolynomialRing, Qp

root = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(root / name) for name in ("sixteen3457", "mixed3457", "higher3457")]
with chdir(root / "higher3457"):
    from targets import char

if not __debug__:
    raise SystemExit("Enable assertions.")
count = 0
for k, p in [(22, 11), (33, 11), (14, 7), (15, 3)]:
    P = Qp(p, 55)
    X = PolynomialRing(P, "X").gen()
    L = P.extension(X**2 - k, names="s")
    for x, y in [(1, 0), (0, 1), (p, p), (1, p), (p, 1), (p * p, p**3)]:
        for i in range(4):
            for m in (1, 2):
                den = m * p**i
                z = (L(x) + y * L.gen()) / den
                target = (int(z.valuation() % 2), int(not z.unit_part().is_square()))
                assert char(ZZ(k), ZZ(p), 0, tuple(map(ZZ, [x, y, den]))) == target
                count += 1
print(count, "ramified local square classes verified.")
