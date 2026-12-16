"""Verify the explicit middle field classes by comparison over a biquadratic field."""

from fibres import points, HERE, support, ROOT
import os, shutil, tempfile

origin = os.getcwd()
with tempfile.TemporaryDirectory(prefix="middle3457-") as name:
    try:
        os.chdir(name)
        shutil.copyfile(ROOT / "higher3457/norm.json", "norm.json")
        from local47 import half
    finally:
        os.chdir(origin)
import localpoints as lp
from rational import row

D = {i: x[0] for i, x in points.items()}
from sage.all import QQ, QuadraticField, NumberField, PolynomialRing, Qp
import json

coeff = {i: u for i, (d, u) in points.items()}


def odd83(a):
    x, y = a.list()
    d = a.parent().gen() ** 2
    if not Qp(83)(QQ(d)).is_square():
        return int(min(x.valuation(83), y.valuation(83)) % 2)
    F = Qp(83, 300)
    z = [F(x) + g * F(y) * F(QQ(d)).sqrt() for g in [1, -1]]
    assert (
        all(t and t.precision_relative() > 12 for t in z)
        and len({t.valuation() % 2 for t in z}) == 1
    )
    return int(z[0].valuation() % 2)


def build(i):
    d = D[i]
    e = D[0]
    K = QuadraticField(d, "r")
    k = K.gen()
    if not i:
        assert lp.pt_at(0, QQ(1)) == coeff[i]
        A = [x * t for x, t in zip(lp.alpha_at(0, k)[:4], row(32))]
    else:
        x = PolynomialRing(QQ, "x").gen()
        F = NumberField(x**4 - 2 * (d + e) * x**2 + (d - e) ** 2, "w")
        w = F.gen()
        r = (w * w + d - e) / (2 * w)
        s = w - r
        assert r * r == d and s * s == e

        def emb(a):
            return sum(u * r**j for j, u in enumerate(K(a).list()))

        def proj(a):
            p, q, h, t = a.list()
            aa = p + h * (d + e) + (q + t * (d + 3 * e)) * k
            bb = q + t * (3 * d + e) + 2 * h * k
            assert emb(aa) + emb(bb) * s == a
            return aa, bb

        b, c, u, v = coeff[i]
        H = lp.trans((F(b), F(c), r * u, r * v), [], lp.pt_at(0, -s), [])[0]
        B = half(H, F)
        lp.check(B)
        A = []
        for j, (a, t) in enumerate(zip(lp.alpha_at(0, s)[:4], row(32))):
            z = a * t * lp.U(B, lp.W[j])
            a0, b0 = proj(z)
            u = (a0 * a0 - e * b0 * b0).sqrt()
            h = 2 * (a0 + u) if a0 + u else 2 * (a0 - u)
            if odd83(h):
                h *= e
            assert (z / emb(h)).is_square()
            A.append(h)

    stored = json.loads((HERE / "middle.json").read_text())[str(i)]
    H = [QQ(x) + k * QQ(y) for x, y in stored]
    assert len(A) == len(H) == 4
    for a, h in zip(A, H):
        assert a and h and (a / h).is_square()
        assert not odd83(h) if i else True
    rr = [
        m
        for m in range(64, 80)
        if all(
            (a.norm() / b).is_square() or (d * a.norm() / b).is_square()
            for a, b in zip(H, row(m))
        )
    ]
    assert len(rr) == 1
    print("Middle field", i, "conjugation mask", rr[0])
    return rr[0]


if __name__ == "__main__":
    assert 83 not in support and D[0] % 83 == 0 and D[0] % (83**2)
    assert all(v % 83 for i, v in D.items() if i)
    assert [build(i) for i in D] == [64, 70, 73, 75, 79]
