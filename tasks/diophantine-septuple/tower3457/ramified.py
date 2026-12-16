"""Audit the ramified quadratic square classes in the seven weight tables.

Let E = K(sqrt(r)) at an odd place of K, with v_K(r) odd.  Put
y = pi_K**floor(v_K(r)/2).  Then w = sqrt(r)/y is a uniformizer of E.
The two bits record valuation parity (high) and the nonsquare character
after removing powers of w (low).

Here the valuation of x is obtained from the norm, since the residue
degree is one.  Divide x by w if its valuation is odd.  The resulting
element A + B sqrt(r) has even valuation.  Its norm N is a square in K:
A dominates B sqrt(r), so N/A^2 is a principal unit.  If the element
is (s + t sqrt(r))^2, then (A +/- sqrt(N))/2 are s^2 and r t^2, in
some order.  Use the sign of smaller valuation to avoid cancellation.
A square test in K, followed by reconstruction of s and t, therefore
checks the unit character without the leading-coefficient formula.

The table audit shares the exact lift data, base embeddings and radical
basis with weights.py.  It multiplies the three factors for each label
before testing the result.  It treats only ramified quadratic extensions
of the local base.  The other entries are checked by weights.py.
"""

import json
from collections import Counter
from hashlib import sha256
from zipfile import ZipFile

from sage.all import PolynomialRing, QQ, Qp, kronecker_symbol

import weights as wt


def norm_class(a, b, r):
    """Return the two-bit class of a + b sqrt(r), for v(r) odd."""
    assert r.valuation() % 2 == 1
    n = a * a - b * b * r
    assert n and n.precision_relative() > 10
    bit = int(n.valuation() % 2)
    if bit:
        y = r.parent().uniformizer() ** (r.valuation() // 2)
        a, b = b * y, a * y / r
        n = a * a - b * b * r
    assert n and n.precision_relative() > 10 and n.is_square()
    h = n.sqrt()
    z = min((a + h, a - h), key=lambda x: x.valuation()) / 2
    assert z and z.precision_relative() > 10 and z.valuation() == a.valuation()
    if z.is_square():
        s = z.sqrt()
        t = b / (2 * s)
    elif (z / r).is_square():
        t = (z / r).sqrt()
        s = b / (2 * t)
    else:
        return 2 * bit + 1
    assert s * s + t * t * r == a and 2 * s * t == b
    return 2 * bit


def field_tests():
    """Compare with Sage's own arithmetic in explicit Eisenstein fields."""
    tests = Counter()
    for p in (3, 5, 7, 11, 13, 19):
        k = Qp(p, 64)
        pi = k(p)
        u = next(j for j in range(2, p) if kronecker_symbol(j, p) == -1)
        X = PolynomialRing(k, "X").gen()
        for unit in (1, u):
            E = k.extension(X**2 - unit * pi, names="w")
            w = E.gen()
            for v in (-3, 1, 5):
                r = unit * pi**v
                y = pi ** (v // 2)
                for a, b in (
                    (1, 0), (u, 0), (pi, 0), (0, 1),
                    (1, pi), (pi, 1), (u, pi**5), (-pi, u),
                    (0, 1 / pi), (pi**2, u / pi**3),
                ):
                    a, b = k(a), k(b)
                    x = E(a) + E(b * y) * w
                    j = int(x.valuation() % 2)
                    answer = 2 * j + int(not (x / w**j).is_square())
                    assert norm_class(a, b, r) == answer
                    assert wt.oddclass([a, b], [k.one(), r]) == answer
                    tests[answer] += 1
    assert sum(tests.values()) == 360 and set(tests) == set(range(4))
    return tests


def lift_coefficients(m):
    with ZipFile(wt.data / "expanded.zip") as archive:
        for i in range(4):
            name = f"{m}-{i}.json"
            content = archive.read(name)
            assert sha256(content).hexdigest() == wt.hashes[name]
            yield [tuple(map(QQ, pair)) for pair in json.loads(content)["lift"]]


def table_tests():
    totals = Counter()
    for chart in wt.midnorm["charts"]:
        m, l = chart["m"], chart["l"]
        lifts = list(lift_coefficients(m))
        table = json.loads((wt.data / "weights" / f"{m}.json").read_text())
        for p in sorted(wt.small):
            if p == 2:
                continue
            F = Qp(p, 140 if p >= 11 else 240)
            K, root = wt.dual(p, F, (wt.d, wt.e)[l])
            for b, z in enumerate([root, -root] if K == F else [root]):
                alpha = wt.alpha_at(l, z)
                rad = [a * c for a, c in zip(alpha, wt.row(m))][:4]
                R, idx, ids, scale = wt.basis(rad)
                if len(R) != 2 or not R[1].valuation() % 2:
                    continue
                totals["branches"] += 1
                rec = table[str(p)][b]
                assert rec["basis"] == idx
                recorded = dict(rec["characters"])
                masks = [s for s in range(16) if not (s >> idx[0]) & 1]
                assert len(rec["characters"]) == 8 and sorted(recorded) == masks
                r = R[1]
                cols = [
                    [(a + z * c) * h for (a, c), h in zip(col, scale)]
                    for col in lifts
                ]
                for mask in masks:
                    pairs = []
                    for col in cols:
                        pair = [K.zero(), K.zero()]
                        for j, t in enumerate(col):
                            pair[ids[j]] += -t if (j & mask).bit_count() % 2 else t
                        pairs.append(pair)
                    for i in range(4):
                        x, y = K.one(), K.zero()
                        for j, (a, c) in enumerate(pairs):
                            if j != i:
                                x, y = x * a + r * y * c, x * c + y * a
                        code = norm_class(x, y, r)
                        assert code == wt.oddclass([x, y], R)
                        assert code == recorded[mask][i], (p, m, b, mask, i)
                        totals["entries"] += 1
                        totals["nonsquare_unit"] += code % 2
                        totals["odd_valuation"] += code // 2
    assert totals["branches"] == 78 and totals["entries"] == 2496
    return totals


if __name__ == "__main__":
    print("Explicit field tests by class", dict(sorted(field_tests().items())))
    print("Ramified quadratic weight tests", dict(table_tests()))
