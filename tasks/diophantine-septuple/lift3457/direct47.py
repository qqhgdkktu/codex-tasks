"""Direct local test for the exceptional embedding of the actual mark 42.

At sqrt(k_1) = 25 modulo 47, all four first radicands split.  Evaluate
the four marked coefficients in all sixteen embeddings, using the
archived polynomials in the radical basis.  This test needs neither
a local point on the eight-cover nor a choice of its Mumford half.
"""

from collections import Counter
import json

from paths import ROOT
from sage.all import QQ, Qp
from vertical import model


def code(x):
    """High bit is valuation parity, low bit is the nonsquare unit bit."""
    assert x and x.precision_relative() > 20
    return 2 * int(x.valuation() % 2) + int(not x.unit_part().is_square())


def check(precision):
    K = Qp(47, precision)
    k, radicands, gamma, _ = model(42)
    z = K(k).sqrt()
    if int(z.residue(1)) != 25:
        z = -z
    assert z * z == K(k) and int(z.residue(1)) == 25

    def evaluate(pair):
        return K(QQ(pair[0])) + z * QQ(pair[1])

    assert len(radicands) == len(gamma) == 4
    basis = [K.one()]
    for pair in radicands:
        a = evaluate(pair)
        assert code(a) == 0
        r = a.sqrt()
        assert r * r == a
        basis.extend([x * r for x in basis])
    assert len(basis) == 16 and all(len(col) == 16 for col in gamma)
    terms = [[x * evaluate(pair) for x, pair in zip(basis, col)] for col in gamma]
    # Recover the twists directly from the seven descent vectors.
    source = ROOT / "unbounded/genus2/certificates/fast_cert.json"
    rows = json.loads(source.read_text())["selmer"]["basis"]
    assert [row["label"] for row in rows] == [
        "T1",
        "T2",
        "T3",
        "T4",
        "D0",
        "eps_1",
        "eps_2",
    ]
    twists = [(0, 0, 0, 0)]
    for row in rows:
        t = [code(K(QQ(q))) for q in row["coords"][:4]]
        assert len(t) == 4
        twists.extend([tuple(a ^ b for a, b in zip(t, v)) for v in twists])
    assert len(twists) == 128

    classes = Counter()
    dimensions = Counter()
    for embedding in range(16):
        signs = [(-1) ** (j & embedding).bit_count() for j in range(16)]
        g = tuple(code(sum(s * y for s, y in zip(signs, col))) for col in terms)
        classes[g] += 1
        for mask, t in enumerate(twists):
            span = {0}
            for a, b in zip(g, t):
                span |= {u ^ a ^ b for u in span}
            assert 1 in span, (embedding, mask, g, t)
            dimensions[len(span).bit_length() - 1] += 1
    assert classes == {
        (3, 0, 2, 3): 4,
        (0, 1, 2, 3): 4,
        (1, 0, 1, 1): 4,
        (2, 1, 1, 1): 4,
    }
    assert dimensions == {1: 512, 2: 1536}
    print("precision", precision, "classes", dict(sorted(classes.items())))
    print(
        "span dimensions",
        dict(sorted(dimensions.items())),
        "checks",
        sum(dimensions.values()),
    )
    return classes, dimensions


if __name__ == "__main__":
    assert check(80) == check(240)
