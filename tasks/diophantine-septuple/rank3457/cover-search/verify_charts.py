"""Reconstruct the search input by exact polynomial and eigenline arithmetic.

No model-generation code is imported. Run with Sage's Python.
    sage -python verify_charts.py GENUS2_FOLDER manifest.json OUTPUT
"""

import json
import math
import sys
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path

from sage.all import QQ, PolynomialRing, identity_matrix, matrix, prod, vector

R = PolynomialRing(QQ, "x0,x1,x2,x3")
x0, x1, x2, x3 = R.gens()
L = matrix(
    R,
    [
        [0, 0, x3, 0, x2, x1],
        [0, -x3, 0, x2, 0, -x0],
        [x3, 0, 0, -x1, -x0, 0],
        [-x2, x1, -x0, 0, 0, 0],
    ],
)
G = matrix(QQ, 6, 6, lambda i, j: QQ(i + j == 5))
Pairs = [(0, 1), (0, 2), (1, 2), (0, 3), (3, 1), (2, 3)]


def original(base, tag):
    name = base / "certificates" / (tag + "_cert.json")
    z = json.loads(name.read_text())
    content = (name.parent / z["certificate"]["companion_file"]).read_bytes()
    assert sha256(content).hexdigest() == z["certificate"]["companion_sha256"]
    (block,) = json.loads(content)["left_blocks"]
    assert block["left_label"] == "eps_1"
    assert block["left_class"] == z["selmer"]["basis"][5]["coords"]
    return z, block


def reconstitute(c, d):
    seq = list(map(QQ, c["sextuple"]))
    roots = [-1 / t for t in seq]
    f6 = QQ(c["integral_sextic"][-1])
    assert f6 == QQ(c["sextic_y_scale"]) ** 2 * prod(seq)
    H = matrix(QQ, 6, 6)
    coeff = d["epsilon_model"]["coefficients"]
    assert len(coeff) == 21
    for (i, j), q in zip(combinations_with_replacement(range(6), 2), coeff):
        H[i, j] = H[j, i] = QQ(q) * (1 + (i == j)) / QQ(d["epsilon_model"]["lambda"])
    weights = []
    for t in roots:
        (ray,) = (G * H - t * identity_matrix(6)).right_kernel().basis()
        weights.append((ray * G * ray) * prod(t - r for r in roots if r != t))
    assert all(weights)
    assert all(
        (weights[j] / weights[5] / QQ(v)).is_square()
        for j, v in enumerate(d["left_class"])
    )
    B = L * H * L.transpose()
    adj = B.adjugate()
    F, rem = adj[3, 3].quo_rem(x3 * x3)
    assert not rem
    k = vector(R, R.gens()).column()
    assert adj == F * k * k.transpose()
    F /= QQ(d["kummer_fk_scale"])
    F = R(F)
    assert F.is_homogeneous() and F.degree() == 4
    ints = [QQ(t) for t in F.coefficients()]
    assert (
        all(t.denominator() == 1 for t in ints)
        and math.gcd(*(int(t) for t in ints)) == 1
    )
    polynomials = [F] + [
        -f6 * (B[i, i] * B[j, j] - B[i, j] * B[j, i]) for i, j in Pairs
    ]
    data = {}
    for i, pol in enumerate(polynomials):
        den = math.lcm(*(int(t.denominator()) for t in pol.coefficients()))
        for exponent, coefficient in pol.dict().items():
            val = QQ(coefficient) * den**2
            assert val.denominator() == 1
            data.setdefault(tuple(exponent), [0] * 7)[i] = int(val)
    lines = [str(len(data))]
    for mon in sorted(data):
        lines.append(" ".join(map(str, (*mon, *data[mon]))))
    return ("\n".join(lines) + "\n").encode("ascii")


def main(base, manifest, out):
    out.mkdir(exist_ok=True)
    master, f = original(base, "fast")
    mirror, r = original(base, "reverse")
    assert master["curve"]["sextuple"] == mirror["curve"]["sextuple"][::-1]
    aa = master["selmer"]["basis"]
    assert [row["label"] for row in aa] == [
        "T1",
        "T2",
        "T3",
        "T4",
        "D0",
        "eps_1",
        "eps_2",
    ]
    bb = mirror["selmer"]["basis"]
    for i in (5, 6):
        w = [QQ(1), *map(QQ, bb[i]["coords"][::-1])]
        assert all(
            (w[j] / w[5] / QQ(a)).is_square() for j, a in enumerate(aa[i]["coords"])
        )
    cols = [list(map(QQ, row["coords"])) for row in aa]
    labels = []
    for mask in range(128):
        cls = [
            prod([QQ(1)] + [v[j] for i, v in enumerate(cols) if mask >> i & 1])
            for j in range(5)
        ]
        assert all(cls) and prod(cls).is_square()
        if mask:
            assert not all(t.is_square() for t in cls)
        labels.append(cls)
    for name, c, d in [("fast", master, f), ("reverse", mirror, r)]:
        raw = reconstitute(c["curve"], d)
        (out / (name + ".in")).write_bytes(raw)
        print(name, sha256(raw).hexdigest())
    rows = json.loads(manifest.read_text())
    assert [r["mask"] for r in rows] == list(range(32, 128))
    assert len({r["input_sha256"] for r in rows}) == 96
    for row in rows:
        mask = row["mask"]
        assert len(row["left_class"]) == 5
        assert all(
            (QQ(x) / y).is_square() for x, y in zip(row["left_class"], labels[mask])
        )
        raw = reconstitute(master["curve"], row)
        assert sha256(raw).hexdigest() == row["input_sha256"], mask
        (out / f"m{mask:03d}.in").write_bytes(raw)
    assert (out / "fast.in").read_bytes() == (out / "m032.in").read_bytes()
    (out / "eps2.in").write_bytes((out / "m064.in").read_bytes())
    print("independent columns 7, masks 32..127, distinct model inputs 96")
    print("eigenline classes, quartics, all diagonal minors and input digests matched")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main(*map(Path, sys.argv[1:]))
