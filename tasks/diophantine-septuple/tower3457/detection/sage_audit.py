"""Cross-check the detection ranks with Sage's number field Hilbert symbols."""

from sage.all import ZZ, QuadraticField, GF, matrix, kronecker_symbol
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
here = Path(__file__).resolve().parent
root = here.parents[1]
sys.path[:0] = [str(here), str(root / "sixteen3457"), str(root / "mixed3457")]
import check
from rational import row
from localpoints import alpha_at

S = list(map(ZZ, check.read(root / "sixteen3457/data/midnorm.json")["P"][1:181]))
src = check.read(root / "rank3457/quadratic/twistpt.json")
data = check.read(here / "samples.json")
assert all(p.is_prime(proof=True) for p in S)
for l, masks in enumerate((check.MASKS[:3], check.MASKS[3:])):
    k = ZZ(src[l]["d"])
    K = QuadraticField(k, "r")
    gens = [tuple(map(ZZ, z)) for z in check.read(here / f"basis-{l}-100.json")]
    for m in masks:
        A = [v * w for v, w in zip(alpha_at(l, K.gen())[:4], row(m)[:4])]
        H = []
        for p, t, expected in data[str(m)]["inertia"]:
            P = K.ideal(p) if t is None else K.ideal(p, K.gen() - t)
            assert P.is_prime()
            bits = [
                int(K.hilbert_symbol(A[r], A[s], P) < 0)
                for r in range(4)
                for s in range(r, 4)
            ]
            assert sum(b << i for i, b in enumerate(bits)) == expected
            H.append(bits)
        assert matrix(GF(2), H).rank() == 10
        probes = data[str(m)]["split"]
        rows = [
            [int(kronecker_symbol(x + t * y, p) < 0) for x, y in gens]
            for p, t in probes
        ]
        assert matrix(GF(2), rows).rank() == len(probes)
        damaged = probes[:-1] + [probes[0]]
        sel = check.read(root / "unbounded/genus2/certificates/fast_cert.json")[
            "selmer"
        ]
        a = check.radicands(m, sel, src[l])
        try:
            check.verify(
                int(k),
                a,
                [(int(x), int(y)) for x, y in gens],
                list(map(int, S)),
                len(probes) + 4,
                damaged,
            )
        except AssertionError:
            pass
        else:
            raise ArithmeticError("repeated place accepted")
        print(
            m,
            "10 certified local pivots",
            len(probes),
            "independent placements, repetition rejected",
            flush=True,
        )
