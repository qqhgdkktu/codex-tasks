"""Identify the last compatibility check after fixing an unmarked central edge.
Run python3 common_neighbours.py /path/to/bank.csv with assertions enabled.
"""

import csv
import sys
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from calibration import DIGEST, regular, sq


def check(path):
    if not __debug__:
        raise SystemExit("Run without -O")
    assert sha256(path.read_bytes()).hexdigest() == DIGEST
    types = Counter()
    valid = set()
    with path.open(newline="") as stream:
        for record in csv.DictReader(stream):
            v = tuple(map(Fraction, record["entries_sorted"].split()))
            assert len(v) == len(set(v)) == 7 and 0 not in v
            (failed,) = [
                set(e)
                for e in combinations(range(7), 2)
                if not sq(1 + v[e[0]] * v[e[1]])
            ]
            five = set(range(7)) - failed
            for I in combinations(sorted(five), 3):
                T = tuple(v[i] for i in I)
                V = sorted(set(range(7)) - set(I))
                if any(regular(T + (v[i],)) for i in V):
                    continue
                marks = [
                    set(e)
                    for e in combinations(V, 2)
                    if regular(T + (v[e[0]], v[e[1]]))
                ]
                if len(marks) > 1:
                    continue
                kind = (
                    "none"
                    if not marks
                    else ("failed", "spoke", "centre")[len(marks[0] - failed)]
                )
                types[kind] += 1
                if kind in ("failed", "none"):
                    valid.add(record["id"])
                if record["id"] == "AS086" and I == (0, 1, 2):
                    print("AS086/123", kind, "mark", sorted(i + 1 for i in marks[0]))
    assert sum(types.values()) == 560
    print(
        "position of the sole regular polynomial or none", dict(sorted(types.items()))
    )
    print("rows with two unmarked triangles meeting along an unmarked edge", len(valid))


if __name__ == "__main__":
    check(Path(sys.argv[1]))
