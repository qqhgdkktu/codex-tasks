"""Independent determinant and Horner check for the three-prime obstruction."""

if not __debug__:
    raise RuntimeError("Enable assertions")
import json
from pathlib import Path
from zipfile import ZipFile
from sage.all import ZZ, QQ, Qp, PolynomialRing, matrix, prod

T = Path(__file__).resolve().parents[2]
A = T / "tower3457/projectors"


def read(f):
    return json.loads((T / f).read_text())


sel = read("unbounded/genus2/certificates/fast_cert.json")["selmer"]
fields = read("rank3457/quadratic/twistpt.json")
S = read("sixteen3457/data/midnorm.json")["P"][1:181]
assert len(set(S)) == 180 and 223 in S and 409 not in S and 487 not in S
with ZipFile(T / "tower3457/data/expanded.zip") as ar:
    H = [
        [tuple(map(QQ, v)) for v in json.loads(ar.read(f"38-{j}.json"))["lift"]]
        for j in range(4)
    ]
k = ZZ(fields[0]["d"])
k1 = ZZ(fields[1]["d"])


def selm(m, j):
    z = prod(ZZ(row["coords"][j]) for r, row in enumerate(sel["basis"]) if (m >> r) & 1)
    t = z.sign()
    q = abs(z)
    for p in map(ZZ, sel["support"]):
        e, q = q.val_unit(p)
        t *= p ** (e % 2)
    assert q.is_square() and (z // t).is_square()
    return t


def rad(m, w):
    return [
        selm(m, j) * (QQ(x) + w * QQ(y)) for j, (x, y) in enumerate(fields[0]["alpha"])
    ]


def val(t):
    assert t and t.precision_relative() > 25, (
        "small precision",
        t.precision_relative(),
    )
    return int(t.valuation())


def norm_check(prec):
    p = 223
    K = Qp(p, prec)
    assert not K(k1).is_square() and not K(k1).valuation()
    t = K(k).sqrt()
    v = []
    for w in (t, -t):
        for m, j in ((47, 0), (50, 3)):
            h = rad(m, w)[j]
            assert not h.is_square() and val(h) == 0
            print("other", m, j, int(w.residue()), int(h.residue()))
        a = rad(38, w)
        bases = [
            prod([x for r, x in enumerate(a) if (mask >> r) & 1], K.one())
            for mask in range(16)
        ]
        values = []
        for z in H:
            h = [K(u) + w * v0 for u, v0 in z]
            # Multiplication by H on the 16-dimensional K-algebra.
            M = matrix(K, 16, 16, lambda i, j: h[i ^ j] * bases[(i ^ j) & j])
            values.append(val(M.det()))
        print("at 223", int(w.residue()), [(val(h), h.is_square()) for h in a], values)
        v.append(values)
    vals = [a + b for a, b in zip(*v)]
    par = [u % 2 for u in vals]
    assert par == [int(selm(112, i).valuation(223) % 2) for i in range(4)]
    print(
        "N valuations", vals, "Kummer", par, "Weil", [(sum(par) - q) % 2 for q in par]
    )
    return par


def face(p, c, D, first, prec):
    K = Qp(p, prec)
    t = K(k).sqrt()
    w = t if int(t.residue()) == c else -t
    assert int(w.residue()) == c
    x = PolynomialRing(K, "x").gen()
    U = K.extension(x * x - D, names="s")
    s = U.gen()
    a = rad(38, w)
    r = []
    for h, (g, d) in zip(a, first):
        assert val(h) == 0
        root = (h / D if d else h).sqrt()
        want = d or g
        if int(root.residue()) != want:
            root = -root
        assert int(root.residue()) == want
        r.append(root * s if d else root)
        assert r[-1] ** 2 == h
    Hcols = [[K(x) + w * y for x, y in row] for row in H]

    def evaluate(row, rr):
        # Horner in the four square roots instead of a monomial table.
        for a in rr:
            row = [x + a * y for x, y in zip(row[::2], row[1::2])]
        return val(row[0])

    bits = []
    allv = []
    for mask in range(16):
        rr = [-y if (mask >> i) & 1 else y for i, y in enumerate(r)]
        vals = [evaluate(row, rr) for row in Hcols]
        allv.append(vals)
        bits.append(sum((v % 2) << i for i, v in enumerate(vals)))
    faces = [bits[t] ^ bits[t ^ 1] ^ bits[t ^ 2] ^ bits[t ^ 3] for t in range(16)]
    print(
        "p",
        p,
        "bits",
        "".join(format(t, "x") for t in bits),
        "range",
        sorted({x for row in allv for x in row}),
        "faces",
        sorted(set(faces)),
    )
    return faces


for prec in (80, 140):
    target = norm_check(prec)
    a = face(409, 291, 7, [(177, 0), (94, 0), (142, 0), (114, 0)], prec)
    b = face(487, 73, 3, [(58, 0), (0, 181), (214, 0), (0, 3)], prec)
    assert all([(s ^ t) >> j & 1 for j in range(4)] == target for s in a for t in b)
    print("all sign choices agree", prec)

for p, c, d, first in [
    (409, 118, 7, [(0, 13), (0, 39), (0, 28), (165, 0)]),
    (487, 414, 3, None),
]:
    if p == 487:
        # Recover an initial square root for the opposite embedding.
        q = Qp(p, 100)
        t = q(k).sqrt()
        if int(t.residue()) != c:
            t = -t
        first = []
        for a in rad(38, t):
            f = a.is_square()
            u = int((a if f else a / d).sqrt().residue())
            first.append((u, 0) if f else (0, u))
    assert not any(face(p, c, d, first, 100))
    print("Opposite base embedding has zero face sums", p)
