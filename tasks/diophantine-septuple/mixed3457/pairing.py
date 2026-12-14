"""Recompute the mixed local signs and the global product. Run in Sage's Python."""

import json
import sys
from pathlib import Path

from sage.all import ZZ, kronecker_symbol, prod

from direct import direct, oddhs, ph
from functions import evaluate, hs, uu
from localpoints import d, e, oddpoint
from outside import check_support, out, small
from special import dyadic, realpoints, sh

if not __debug__:
    raise SystemExit("Assertions required")


def places(p, second=False):
    if p == 0:
        return realpoints(6144, 7) if second else realpoints(5100)
    if p == 2:
        return dyadic(420, 7) if second else dyadic(380)
    if second:
        return oddpoint(p, 180 if p < 17 else 90, 13)
    return oddpoint(p, 180 if p < 17 else 90)


def compute(p, second=False):
    norms = [1] * 8
    vals = []
    for pt in places(p, second):
        l, r, _, _ = pt
        signs = []
        for i in range(4):
            a = uu(l, i, r)
            g = evaluate(pt, i, real=not p)
            if not second:
                g2 = direct(pt, i, real=not p)
                if p:
                    assert (g / g2).is_square()
                else:
                    assert g * g2 > 0
            if p:
                assert min(g.precision_relative(), a.precision_relative()) > 10
                sign = sh(a, g) if p == 2 else hs(a, g)
                if not second:
                    assert sign == (ph(a, g2, l) if p == 2 else oddhs(a, g2))
                norms[4 * l + i] *= g if g.parent().degree() == 1 else g.norm()
            else:
                assert not g.contains_zero() and not a.contains_zero()
                sign = -1 if g < 0 and a < 0 else 1
                norms[4 * l + i] *= 1 if g > 0 else -1
            signs.append(int(sign))
        vals.append([l, signs])
    if p:
        assert all(t.precision_relative() > 8 for t in norms)
        norms = [
            [int(t.valuation() % 2), int(t.unit_part().residue(3 if p == 2 else 1))]
            for t in norms
        ]
    return int(prod(prod(v) for l, v in vals)), vals, norms


def regular():
    signs = {}
    local = {}
    for p in [0] + small:
        a, vals, norms = compute(p)
        b, _, norms2 = compute(p, True)
        assert a == b
        for x, y in zip(norms, norms2):
            if p == 0 or p == 2:
                assert x == y
            else:
                assert x[0] == y[0] and kronecker_symbol(x[1] * y[1], p) == 1
        print("place", p, a, vals, flush=True)
        signs[str(p)] = a
        local[str(p)] = norms
    assert signs["2"] == -1 and signs["0"] == 1
    assert sum(signs[str(p)] < 0 for p in small if p != 2) == 32
    return local, signs


def auxiliary():
    check_support()
    y = [out(l, i) for l in range(2) for i in range(4)]
    counts = [
        sum(sum(a * b for a, b in values) % 2 for values in row.values()) for row in y
    ]
    assert counts == [30, 36, 44, 44, 39, 38, 33, 35]
    print("Auxiliary negative signs by field and index", counts, sum(counts))
    return y


def reciprocity(x, y):
    sizes = []
    for j in range(8):
        t = (
            x["0"][j]
            * prod(ZZ(p) for p, b in x.items() if p != "0" and b[j][0])
            * prod(
                ZZ(p)
                for p, b in y[j].items()
                if sum(c[0] for c in b) % 2
                and kronecker_symbol((d, e)[j // 4], ZZ(p)) != -1
            )
        )
        for p, b in x.items():
            if p == "0":
                continue
            p = ZZ(p)
            v, q = t.val_unit(p)
            assert v == b[j][0]
            if p == 2:
                assert q % 8 == b[j][1] % 8
            else:
                assert kronecker_symbol(q * b[j][1], p) == 1
        sizes.append(int(t.nbits()))
    print("Eight norm square classes, bit lengths", sizes)
    assert sizes == [3269, 2481, 2655, 2843, 5001, 3799, 2405, 3693]


def run():
    x, s = regular()
    y = auxiliary()
    reciprocity(x, y)
    aux = (-1) ** sum(a * b for row in y for q in row.values() for a, b in q)
    total = prod(s.values()) * aux
    print(
        "Real",
        s["0"],
        "dyadic",
        s["2"],
        "75 odd places",
        prod(s[str(p)] for p in small if p != 2),
        "auxiliary",
        aux,
    )
    assert total == 1
    print("Global sign +1, mixed pairing 0")
    if len(sys.argv) == 2:
        path = Path(sys.argv[1])
        with path.open("x") as file:
            json.dump(
                {"local": x, "signs": s, "vertical": y}, file, sort_keys=True, indent=2
            )


if __name__ == "__main__":
    run()
