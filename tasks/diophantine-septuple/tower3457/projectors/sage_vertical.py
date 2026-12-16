"""Second local computation with Sage p-adic fields and independent root choices."""

from pathlib import Path
import json, sys
from zipfile import ZipFile
from sage.all import ZZ, QQ, Qp, prod, kronecker_symbol, Qq

here = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(here),
    str(here.parent / "sixteen3457"),
    str(here.parent / "mixed3457"),
]
from weights import small, row, d, e, alpha_at
from localpoints import W


def get(m, i):
    l = int(m not in (47, 50, 38))
    k = [d, e][l]
    recs = json.loads(
        ZipFile(here / "projectors" / f"{m}-{i}.zip").read("projector.json")
    )["factors"]

    def parse(row):
        return [tuple(map(QQ, v)) for v in row]

    raw = [(M, N, P, *parse(coef)) for M, N, P, *coef in recs]
    gamma = list(
        map(
            parse,
            json.loads(
                ZipFile(here.parent / "sixteen3457/data/models.zip").read(f"{m}.json")
            ),
        )
    )
    z = ZipFile(here / "data/expanded.zip")
    h = [parse(json.loads(z.read(f"{m}-{j}.json"))["lift"]) for j in range(4)]
    return k, l, raw, gamma, h


def case(m, i, p, c, prec=70):
    k, l, raw, gamma, h = c
    assert p > 2 and p not in small and p.is_prime() and kronecker_symbol(k, p) == 1
    assert len(set(z % p for z in W)) == 5
    K = Qp(p, prec)
    U = Qq(p * p, prec, names="w")
    r0 = K(k).sqrt()
    D = [W[i] - w for j, w in enumerate(W) if j != i]

    def choose(v, s):
        return prod([t for j, t in enumerate(v) if s >> j & 1], U.one())

    D0 = [U(x).sqrt() for x in D]
    D1 = [choose(D0, n) for n in range(16)]
    count = neg = skip = 0
    table = []
    for r in [r0, -r0]:
        al = [y * x for y, x in zip(alpha_at(l, r), row(m))][:4]
        assert all(not int(v.valuation()) % 2 for v in al)
        inert = [j for j, z in enumerate(al) if not z.is_square()]
        ar = [U(a).sqrt() for a in al]

        def base(q):
            return U(q[0] + q[1] * r)

        gma = [[base(x) for x in y] for y in gamma]
        h0 = [[base(x) for x in y] for y in h]
        fac = [
            (M, N, P, base(A), base(B), base(C), base(V)) for M, N, P, A, B, C, V in raw
        ]
        for mask in range(16):
            if inert and mask >> inert[0] & 1:
                continue
            b = [(-v if mask >> j & 1 else v) for j, v in enumerate(ar)]
            br = [choose(b, s) for s in range(16)]

            def evaluate(coeffs):
                return sum([a * b for a, b in zip(coeffs, br)])

            G = list(map(evaluate, gma))
            assert all(a and a.precision_relative() > 10 for a in G)
            assert all(a.valuation() % 2 == 0 for a in G), (m, i, p, mask, "gamma")
            B = prod([evaluate(h0[j]) for j in range(4) if j != i])
            assert B and B.precision_relative() > 10
            if B.valuation() % 2:
                skip += 1
                table.append((int(r.residue()), mask, "odd"))
                continue
            u = B.unit_part().residue()
            q = p * p if inert else p
            assert u ** (q - 1) == 1
            ns = int(u ** ((q - 1) // 2) != 1)
            t = v = 0
            for M, N, P, A, Y, C, V in fac:
                X = A + Y * br[M]
                Y = (C + V * br[M]) * br[P] * D1[N]
                a, b = X + Y, X - Y
                assert (
                    a and b and min(a.precision_relative(), b.precision_relative()) > 10
                )
                v += a.valuation()
                if N.bit_count() % 2:
                    t += a.valuation() + b.valuation()
            assert t % 2 == 0
            parity = (t // 2 - v) % 2
            count += 1
            neg += parity * ns
            table.append(
                (
                    int(r.residue()),
                    mask,
                    int(B.valuation()),
                    ns,
                    int(t // 2),
                    int(v),
                    int(parity * ns),
                )
            )
    assert skip == 0

    return table


def counts(table):
    return [len(table), sum(row[-1] for row in table)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    expected = json.loads((here / "data/local-products.json").read_text())
    for key in expected["labels"]:
        m, i = map(int, key.split("-"))
        z = get(m, i)
        for p0 in expected["primes"]:
            p = ZZ(p0)
            a = counts(case(m, i, p, z))
            assert a == expected["values"][str(p)][key], (p, key, a)
        print(key, len(expected["primes"]), "local products agree", flush=True)
    a = counts(case(47, 0, ZZ(563), get(47, 0)))
    assert a == [24, 7]
    print("Additional single-projector test at 563", a)
