"""Re-evaluate the single-factor and joint exclusions directly in Sage local fields."""

import json
import sys

from next_step import multipliers
from octic import HERE, model
from sage.all import QQ, ZZ, Qp

if not __debug__:
    raise SystemExit("Enable assertions.")


def lean(rows):
    a = [
        "import Std",
        "/- Mikita Aharodni. Three valuation differences in each of 52 pairs of products. -/",
        "namespace S3457.Masks",
        "def evenDot (r k : Nat) : Bool :=",
        "  ((List.range 4).foldl (fun s i => if r.testBit i && k.testBit i then s + 1 else s) 0) % 2 == 0",
        "def remaining (rows : List Nat) : List Nat :=",
        "  (List.range 16).filter (fun k => rows.all (fun r => evenDot r k))",
        "def inputs : List (List Nat) := [",
    ]
    a += [
        ("  " + str(r) + ("," if i < len(rows) - 1 else "")) for i, r in enumerate(rows)
    ]
    a += [
        "  ]",
        "set_option maxRecDepth 8192",
        "set_option maxHeartbeats 3200000",
        "theorem all_masks : inputs.length = 52 ∧",
        "    inputs.all (fun rs => remaining rs == [0,15]) = true := by decide +kernel",
        "#print axioms all_masks",
        "#check all_masks",
        "end S3457.Masks",
    ]
    return "\n".join(a) + "\n"


def main():
    data = json.loads((HERE / "corrected.json").read_text())
    both = json.loads((HERE / "both.json").read_text())
    ind = json.loads((HERE / "independence.json").read_text())
    leanrows = []
    number = 0
    assert len(both) == 104 and len(ind) == 52
    for i in range(13):
        d, a, _, _ = model(i)

        def local(p, r, s, d=d, a=a):
            assert ZZ(p).is_prime(proof=True) and p != 2
            P = Qp(p, 100)
            z = P(d).sqrt()
            if int(z.residue()) != r:
                z = -z
            assert int(z.residue()) == r and r

            def eval0(z0):
                return P(QQ(z0[0])) + P(QQ(z0[1])) * z

            rad = list(map(eval0, a))
            assert all(x.valuation() == 0 for x in rad)
            assert not rad[0].is_square()
            t = rad[1].sqrt()
            if int(t.residue()) != s:
                t = -t
            assert int(t.residue()) == s and s

            def valuations(c):
                x, y = map(eval0, c)
                vals = [x + y * t, x - y * t]
                assert all(g and g.precision_relative() > 20 for g in vals)
                return [int(g.valuation()) for g in vals]

            return rad, valuations

        for j in range(4):
            C = multipliers(i, j, data)
            for h in (2, 3):
                witnesses = both[f"{i}-{j}-{h}"]
                assert len(witnesses) == 2
                for pos, (p, r, s, u, w) in enumerate(witnesses):
                    rad, orders = local(p, r, s)
                    assert not (rad[h] * rad[0] ** pos).is_square()
                    assert orders(C[h]) == [u, w] and u % 2 and not w % 2
                    number += 1
            rows, (p0, r0) = ind[f"{i}-{j}"]
            assert len(rows) == 3
            patterns = []
            for p, r, s, mask in rows:
                rad, orders = local(p, r, s)
                v = 0
                for h in (2, 3):
                    x, y = orders(C[h])
                    q = (x - y) % 2
                    v = 4 * v + (q if rad[h].is_square() else 2 * q)
                v = (v % 4) * 4 + v // 4
                assert v == mask
                patterns.append(v)
            leanrows.append(patterns)
            assert ZZ(p0).is_prime(proof=True) and p0 != 2
            P = Qp(p0, 125)
            z = P(d).sqrt()
            if int(z.residue()) != r0:
                z = -z
            assert int(z.residue()) == r0 and r0

            def val(c, z=z, P=P):
                return P(QQ(c[0])) + P(QQ(c[1])) * z

            n = P(1)
            for h in (2, 3):
                x, y = map(val, C[h])
                n *= x * x - val(a[1]) * y * y
            assert n and n.precision_relative() > 20 and not n.is_square()
    print("Local exclusions rechecked with SageMath", number)
    print(
        "Three parity masks and a nonsquare norm verified in each of",
        len(leanrows),
        "rows.",
    )
    path = HERE / "Masks.lean"
    txt = lean(leanrows)
    if sys.argv[1:] == ["--write-lean"]:
        path.write_text(txt)
    assert path.read_text() == txt


if __name__ == "__main__":
    main()
