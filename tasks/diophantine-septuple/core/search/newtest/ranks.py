"""Audit all 16 quotient certificates and aggregate the Jacobian rank bounds.

Run with SageMath's Python. The only argument is bank.csv from the pinned
supplement. The argument for independence of distinct character spaces is
given in the paper. All output ranks are lower bounds.
"""

import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import check_jacobian
import quartics

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
sys.path.insert(0, str(PARENT))
import verify


def main(path):
    # Reconstruct each curve, check every point and verify its reduction
    # maps BEFORE adding counts extracted from the certificate files.
    triples = PARENT / "relations.jsonl"
    extra = PARENT / "directions.jsonl"
    verify.replay(path, triples, extra)
    a = defaultdict(dict)
    for rec in map(json.loads, triples.read_text().splitlines()):
        k = rec["name"]
        tr = rec["triple"]
        assert a[k].setdefault(tr, rec["rank"]) == rec["rank"]
    for rec in map(json.loads, extra.read_text().splitlines()):
        a[rec["name"]][rec["triple"]] += len(rec["extra"])
    b = quartics.replay(path, HERE / "quartics.jsonl")
    c = HERE / "jacobian.jsonl"
    check_jacobian.replay(path, c)
    assert (
        set(a) == set(b) == {r[0] for r in map(json.loads, c.read_text().splitlines())}
    )
    counts = Counter()
    triples_hist = Counter()
    with open("rank-bounds.csv", "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(("id", "cubic_sum", "quartic_sum", "genus_two", "lower_bound"))
        for name in sorted(a):
            p = list(a[name].values())
            q = b[name]
            assert len(p) == 10 and len(q) == 5 and min(p + q) >= 3
            triples_hist.update(p)
            h = sum(p) + sum(q) + 3
            out.writerow((name, sum(p), sum(q), 3, h))
            counts[h] += 1
    print("Cubic lower bounds with extra points", dict(sorted(triples_hist.items())))
    print("Genus 17 lower bounds", dict(sorted(counts.items())))
    assert sum(counts.values()) == 92 and min(counts) == 63 and max(counts) == 87


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    main(Path(sys.argv[1]))
