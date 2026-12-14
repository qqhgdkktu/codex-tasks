"""Cross-check every saved local row with PARI on the unshifted rational cubic."""

import csv
import sys
from fractions import Fraction as Q
from math import lcm, prod

from cypari2 import Pari
from hilbert import Triple, source


def run(seeds, cert):
    T = source(seeds)
    pari = Pari()
    models = {}
    rows = 0
    symbols = 0
    places = set()
    with open(cert, newline="") as src:
        for record in csv.DictReader(src):
            I = record["I"]
            p, d = int(record["p"]), int(record["d"])
            places.add(p)
            a, b, c = (T[int(z)] for z in I)
            L = lcm((c - a).denominator, (c - b).denominator)
            X = Q(record["x"]) / (L * L) - d * c
            Y2 = prod(X + t * d for t in (a, b, c))
            assert Y2
            if p == 0:
                assert Y2 > 0
            else:
                value = pari(str(Y2))
                w = int(pari.valuation(value, p))
                assert w % 2 == 0
                t = value / (pari(p) ** w)
                if p == 2:
                    assert int(pari.lift(pari.Mod(t, 8))) == 1
                else:
                    assert pari.kronecker(pari.lift(pari.Mod(t, p)), p) == 1
            q = [pari(str(X + t * d)) for t in (a, b, c)]
            if I not in models:
                models[I] = Triple(I, T)
            bits = []
            for z in models[I].Z:
                h = [int(pari.hilbert(z, qi, p)) for qi in q]
                assert all(i in (1, -1) for i in h)
                bits.extend([int(h[k] != h[2]) for k in (0, 1)])
                symbols += 3
            assert sum(v << i for i, v in enumerate(bits)) == int(record["row"], 16)
            rows += 1
    assert rows == 5373
    print(
        "PARI",
        pari.version(),
        "verified",
        rows,
        "witnesses over",
        len(places),
        "places",
    )
    print("Individual Hilbert symbols", symbols, "with", len(models), "triples")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    run(*sys.argv[1:])
