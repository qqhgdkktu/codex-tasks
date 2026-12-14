"""Recompute the supplementary rank bounds directly from rational cubics.

Use cypari2, passing S3457.csv, twists.csv and extra.csv in that order.
The PARI backend is shared with the main run. The starting models, seed,
input construction, and Kummer check use independent implementations.
"""

import csv
import sys
from fractions import Fraction as Q
from itertools import combinations
from math import prod

from cypari2 import Pari
from hilbert import Triple, source


def run(seeds, table, supplement):
    T = source(seeds)
    with open(table, newline="") as src:
        omitted = [int(r["D"]) for r in csv.DictReader(src) if r["I"] == "-"]
    with open(supplement, newline="") as src:
        rows = list(csv.DictReader(src))
    assert len(rows) == len(omitted) == 31 and sorted(
        int(r["D"]) for r in rows
    ) == sorted(omitted)
    pari = Pari()
    pari.allocatemem(256000000, 1000000000, silent=True)
    print("PARI", pari.version())
    print("D,I,rank_lower,rank_upper,auxiliary_s")
    for j, row in enumerate(rows):
        D = int(row["D"])
        I = row["I"]
        M = Triple(I, T)
        assert M.verify(D) - 2 == int(row["k"]) == 2
        a, b, c = (D * T[int(i)] for i in I)
        # y^2 = (X+a)(X+b)(X+c), without shifting a root to zero.
        coeff = [Q(0), a + b + c, Q(0), a * b + b * c + a * c, a * b * c]
        E = pari.ellinit([pari(str(r)) for r in coeff])
        disc = 16 * prod((u - v) ** 2 for u, v in combinations([a, b, c], 2))
        assert E.disc() == pari(str(disc))
        pari.setrand(24001 + 2 * j)
        result = pari.ellrank(E)
        print(D, I, *result[:3], sep=",", flush=True)
        assert int(result[0]) == int(result[1]) == 0
    print("All 31 supplementary upper bounds are zero")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    run(*sys.argv[1:])
