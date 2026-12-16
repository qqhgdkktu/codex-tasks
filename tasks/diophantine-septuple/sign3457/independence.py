"""Small-prime characters witnessing the independence of the auxiliary radicals."""

from itertools import combinations
import json
from pathlib import Path
from math import isqrt

root = Path(__file__).resolve().parents[1]
W = list(
    map(
        int,
        json.loads((root / "unbounded/genus2/certificates/fast_cert.json").read_text())[
            "curve"
        ]["quintic_roots"],
    )
)
K = [
    int(a["d"])
    for a in json.loads((root / "rank3457/quadratic/twistpt.json").read_text())
]
primes = [29, 31, 37, 41, 59, 73, 103, 109, 127, 139, 149, 151, 157]
assert len(K) == 2 and len(W) == 5
for p in primes:
    assert p > 2 and all(p % q for q in range(2, isqrt(p) + 1))
V = {0}
for x in [-1] + [a - b for a, b in combinations(W, 2)] + K:
    vals = [pow(x, (p - 1) // 2, p) for p in primes]
    assert all(vals)
    w = sum(int(a != 1) << i for i, a in enumerate(vals))
    assert w not in V
    V |= {a ^ w for a in V}
assert len(V) == 8192
print(
    "Independent rational classes: -1, ten branch differences, both base radicands. Rank 13."
)
