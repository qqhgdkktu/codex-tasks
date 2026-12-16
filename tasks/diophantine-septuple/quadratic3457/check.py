"""Run from any directory. Optionally compare data with a sibling task checkout."""

import csv
import subprocess
import sys

from data import HERE, Path, Q, T, packet

with (HERE / "S3457.csv").open() as f:
    assert tuple(map(Q, next(csv.reader(f))[1].split())) == T

if len(sys.argv) > 1:
    root = Path(sys.argv[1])
    with (root / "unbounded/S3457.csv").open() as f:
        assert tuple(map(Q, next(csv.reader(f))[1].split())) == T
    rows = (root / "torsion3457/lift3.txt").read_text().splitlines()[1:]
    assert all(
        list(map(int, rows[int(i)].split())) == v for i, v in packet["sieve"].items()
    )
    periods = dict(
        tuple(map(int, l.split()))
        for l in (root / "torsion3457/periods.txt").read_text().splitlines()
    )
    assert all(periods[int(p)] == r for p, r in packet["periods"].items())
    print("Input packet matches S3457.csv, lift3.txt and periods.txt.", flush=True)
# Verify that every independent entry point actually ran.
markers = {
    "anchors": "torsion survivors",
    "selmer": "duplicate dyadic witness rejected",
    "sieve": "missing first sieve witness rejected",
    "kummer": "B(A,A) recovers duplication",
    "corrections": "Local boundary control at 199",
    "tangent": "dets [27, 56, 55]",
    "slopes": "Fixed test 83 746 42 57 59 27 27 49",
    "direct": "J - 2 E: 49",
    "deep": "Formal depth 5 normalized residues (35, 47, 54)",
}
for name, marker in markers.items():
    print("---", name, flush=True)
    out = subprocess.run(
        [sys.executable, "-B", str(HERE / (name + ".py"))],
        check=True,
        stdout=subprocess.PIPE,
        text=True,
    ).stdout
    print(out, end="", flush=True)
    assert marker in out, (name, marker)
print("All finite checks passed.")
