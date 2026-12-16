"""Embedded marked fibres over the five quadratic bases."""

import os, json, shutil, tempfile, sys

__all__ = [
    "ll",
    "fn",
    "nrm",
    "prod",
    "Qp",
    "D",
    "rd",
    "proj",
    "chart",
    "prep",
    "K0",
    "row",
    "QQ",
    "ZZ",
    "memo",
    "A0",
    "W",
    "U",
    "embed",
    "lp",
]
from pathlib import Path
from functools import lru_cache as memo

HERE = Path(__file__).resolve().parent
root = Path(os.environ.get("CHECK_BASE", HERE.parent))
sys.path.insert(0, str(root / "lift3457"))
from paths import ROOT

assert ROOT == root
rd = lambda p: json.loads((root / p).read_text())
D = {int(i): int(p["d"]) for i, p in rd("fibres3457/points.json").items()}
cwd = Path.cwd()
with tempfile.TemporaryDirectory() as work:
    try:
        os.chdir(work)
        shutil.copyfile(root / "higher3457/norm.json", "norm.json")
        Path("rational.json").write_text(
            json.dumps(rd("sixteen3457/data/factors.json")["32"])
        )
        import localpoints as lp
        from localpoints import W, nrm, U
        from local47 import half
        from rational import row
        import local_lift as ll
        import functions as fn
        from marks import shiftdata
        from models import basepoint
        from shift import install

        install()

    finally:
        os.chdir(cwd)
from sage.all import QQ, ZZ, prod, QuadraticField, NumberField, PolynomialRing, Qp

S = rd("fibres3457/middle.json")
K0 = QuadraticField(D[0], "s")
A0 = lp.alpha_at(0, K0.gen())
assert all(
    (a / (QQ(x) + K0.gen() * QQ(y))).is_square() for (x, y), a in zip(S["0"], A0)
)
assert D[0] == lp.d


@memo(None)
def prep(i):
    d = D[i]
    e = D[0]
    K = QuadraticField(d, "r") if i else K0
    k = K.gen()
    H = [QQ(x) + k * QQ(y) for x, y in S[str(i)]]
    if not i:
        return K, K, k, k, None, H
    x = PolynomialRing(QQ, "x").gen()
    F = NumberField(x**4 - 2 * (d + e) * x**2 + (d - e) ** 2, "w")
    w = F.gen()
    r = (w * w + d - e) / (2 * w)
    s = w - r
    assert (r * r, s * s) == (d, e)
    b, c, u, v = map(QQ, rd("fibres3457/points.json")[str(i)]["R"])
    C = lp.trans((F(b), F(c), r * u, r * v), [], lp.pt_at(0, -s), [])[0]
    B = half(C, F)
    lp.check(B)
    return K, F, r, s, B, H


def embed(x, r):
    return x[0] + x[1] * r


def proj(i, K, a):
    d, e = D[i], D[0]
    p, q, h, t = a.list()
    return (
        p + h * (d + e) + (q + t * (d + 3 * e)) * K.gen(),
        q + t * (3 * d + e) + 2 * h * K.gen(),
    )


@memo(None)
def chart(i, m):
    K, F, r, s, B, H = prep(i)
    delta = row(m) if m else [ZZ(1)] * 5
    a = [h * t for h, t in zip(H, delta)]
    if not i:
        Y = tuple(map(F, shiftdata(32 ^ m)[0] if m else basepoint()[0]))
    else:
        Y = B
        for j, w in enumerate(W[:4]):
            if m >> j & 1:
                Y = lp.ptadd(Y, F(w), F(0))
        if m & 16:
            z = QQ(lp.crt["curve"]["P0_W"])
            Y = lp.ptadd(Y, F(z), F(lp.fvalue(z).sqrt()))
    lp.check(Y)
    assert Y[0] ** 2 != 4 * Y[1]
    Z = []
    for j, w in enumerate(W[:4]):
        u = U(Y, w) / (embed(A0[j], s) * embed(a[j], r))
        z = u.sqrt()
        assert z and z * z == u, (i, m, j)
        Z.append(z)
    return a, Y, Z
