"""Independent local recurrence for 47-0. Invoke with Sage's Python."""

from vertical import run

if not __debug__:
    raise RuntimeError("Enable assertions")
import json
from pathlib import Path
from zipfile import ZipFile

T = Path(__file__).resolve().parents[2]
A = T / "tower3457/projectors"


def bundle(f, k):
    with ZipFile(f) as z:
        return json.loads(z.read(k))


proj = bundle(A / "47-0.zip", "projector.json")
H = [
    bundle(T / "tower3457/data/expanded.zip", f"47-{j}.json")["lift"] for j in range(4)
]
gam = bundle(T / "sixteen3457/data/models.zip", "47.json")
cert = json.loads((T / "unbounded/genus2/certificates/fast_cert.json").read_text())
K = json.loads((T / "rank3457/quadratic/twistpt.json").read_text())[0]

from sage.all import ZZ, QQ, Qp, PolynomialRing, prod


def qpair(r):
    return tuple(map(QQ, r))


weights = [list(map(qpair, row)) for row in H]
gammas = [list(map(qpair, row)) for row in gam]
scales = [list(map(qpair, row)) for row in proj["roots"]]
factors = [(M, N, P, tuple(map(qpair, t))) for M, N, P, *t in proj["factors"]]
W = list(map(ZZ, cert["curve"]["quintic_roots"]))
raw = [
    prod(
        ZZ(c["coords"][j])
        for n, c in enumerate(cert["selmer"]["basis"])
        if (47 >> n) & 1
    )
    for j in range(4)
]
# Avoid factoring: after removing support the residual is a positive square.
rad = []
for j, n in enumerate(raw):
    z = n.sign()
    n = abs(n)
    for t in map(ZZ, cert["selmer"]["support"]):
        e, n = n.val_unit(t)
        z *= t ** (e % 2)
    assert n.is_square()
    rad.append(tuple(z * t for t in qpair(K["alpha"][j])))


def check(p, prec=55):
    Q = Qp(p, prec)
    x = PolynomialRing(Q, "x").gen()
    u = next(t for t in range(2, p) if not Q(t).is_square())
    U = Q.extension(x**2 - u, names="s")
    s = U.gen()

    def v(t):
        assert t and t.precision_relative() > 20
        return int(t.valuation())

    def root(t):
        a = Q(t)
        assert v(a) == 0
        z = not a.is_square()
        g = (a / u if z else a).sqrt()
        g = -g if ZZ(g.residue()) > p // 2 else g
        ret = g * s if z else g
        assert ret**2 == a
        return ret, z

    def mono(r, t):
        return prod((e for j, e in enumerate(r) if t >> j & 1), Q.one())

    aux = [root(W[0] - a)[0] for a in W[1:]]
    out = []
    normal = []
    kroot = Q(ZZ(K["d"])).sqrt()
    for base in [kroot, -kroot]:

        def ev(pair):
            return Q(pair[0]) + Q(pair[1]) * base

        gr = [root(ev(r)) for r in rad]
        flip = sum(1 << j for j, (_, t) in enumerate(gr) if t)
        ff = [(M, N, P, *map(ev, g)) for M, N, P, g in factors]
        rows = [
            [list(map(ev, y)) for y in batch] for batch in [gammas, weights, scales]
        ]
        for mask in range(16):
            if flip and mask & (flip & -flip):
                continue
            roots = [(-1 if mask >> j & 1 else 1) * t for j, (t, _) in enumerate(gr)]
            mb = [mono(roots, m) for m in range(16)]

            def apply(vec):
                return sum(x * y for x, y in zip(vec, mb))

            g, B, S = [[apply(y) for y in batch] for batch in rows]
            g.append(prod(g))
            assert all(v(x) % 2 == 0 for x in g)
            beta = B[1] * B[2] * B[3]
            assert v(beta) % 2 == 0
            assert (beta.parent() == U) == bool(flip)
            ns = int(not beta.is_square())
            data = []
            Lambda = [Q.one() for _ in range(4)]
            for M, N, P, a, b, c, d in ff:
                left = a + b * mb[M]
                right = (c + d * mb[M]) * mb[P] * mono(aux, N)
                norm = left**2 - right**2
                assert v(norm) == v(left + right) + v(left - right)
                for j in range(4):
                    if (N >> j) & 1:
                        Lambda[j] *= norm
                data.append((N, v(left + right), v(left - right)))
            sp = []
            for j in range(4):
                assert S[j] ** 2 == g[0] * g[j + 1] * Lambda[j]
                sp.append(S[j] / Lambda[j])

            def recurrence(origin, order):
                def valL(N, l, h, m):
                    return h if (m & N).bit_count() % 2 else l

                valK = -sum(
                    valL(N, l, h, origin) for N, l, h in data if N.bit_count() % 2 == 0
                )
                m = origin
                vw = 0
                for j in order:
                    valBj = v(sp[j]) + sum(
                        valL(N, l, h, m) for N, l, h in data if (N >> j) & 1
                    )
                    vw += (v(g[0]) + v(g[j + 1])) // 2 - valBj
                    m ^= 1 << j
                return valK + vw

            vg = recurrence(0, [3, 1, 2, 0])
            assert all((recurrence(m, [1, 0, 2, 3]) - vg) % 2 == 0 for m in range(16))
            sign = (-1) ** ((vg * ns) % 2)
            out.append(
                (int(base.residue()), mask, 2 if flip else 1, v(beta), ns, vg, sign)
            )
    return sorted(out)


if __name__ == "__main__":
    for p in (1097, 563):
        z = check(p)
        print(
            "computed",
            p,
            len(z),
            sum(x[-1] < 0 for x in z),
            [x[:2] for x in z if x[-1] < 0],
            flush=True,
        )
        test = dict(
            (k, [list(q) for q in rows]) for k, rows in run(p, 12, [(47, 0)]).items()
        )["47-0"]
        assert z == sorted(tuple(t[:5] + [t[5] - t[6], t[7]]) for t in test)
        print("full match", p, flush=True)
