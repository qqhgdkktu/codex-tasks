"""Check 4 input packets against the earlier 67 local and 29 rStation 222/224 rows."""

import csv
import json
import sys
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import isqrt
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable assertions.")


def read(path):
    return json.loads(Path(path).read_text())


def tag(values):
    z = list(map(Q, values))
    assert len(set(z)) == len(z) == 6 and all(z)
    for x, y in combinations(z, 2):
        t = 1 + x * y
        assert t >= 0 and all(isqrt(w) ** 2 == w for w in [t.numerator, t.denominator])
    # Normalize each ordered triple to 0,1,infinity and sort the three remaining cross ratios.
    return min(
        tuple(
            sorted(
                (x - a) * (b - c) / ((x - c) * (b - a))
                for x in z
                if x != a and x != b and x != c
            )
        )
        for a, b, c in permutations(z, 3)
    )


def known(root):
    local = list(csv.reader((root / "results.csv").open()))[1:]
    papers = read(root / "rows.json")
    assert len(local) == 67 and sum(row[1] == "excluded" for row in local) == 66
    assert {k: len(v) for k, v in papers.items()} == {"222": 9, "224": 20}
    old = {}
    for key, seq in [(row[0], row[8:]) for row in local] + [
        (k, v) for d in papers.values() for k, v in d.items()
    ]:
        h = tag(seq)
        if h in old:
            assert old[h] == key
        old[h] = key
    assert len(old) == 88
    print(
        "Earlier rows: 67 (66 labelled excluded), plus 9 and 20, giving 88 distinct projective classes."
    )
    return old


def compare(root, packets):
    old = known(root)
    seen = set()
    for path in packets:
        data = read(path)
        key = tag(data["T"])
        print(
            path.parent.name,
            "prior match",
            old.get(key),
            "previous packet match",
            key in seen,
        )
        assert key not in old and key not in seen
        seen.add(key)
    assert len(seen) == 4
    print("Four distinct projective classes absent from these earlier tables.")


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    if len(sys.argv) > 1:
        old = Path(sys.argv[1])
        for name in ["unbounded/results.csv", "ideals3457/rows.json"]:
            assert (old / name).read_bytes() == (
                root / "comparison" / Path(name).name
            ).read_bytes()
    compare(root / "comparison", [root / f"v{i}/packet.json" for i in [3, 7, 9, 11]])
