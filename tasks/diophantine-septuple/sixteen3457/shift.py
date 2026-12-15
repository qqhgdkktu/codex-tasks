"""Install a local twisted model in process. Nothing is written to the source repository."""

from pathlib import Path
import json
from sage.all import ZZ, QQ, lcm, gcd, prod, QuadraticField
import localpoints as lp
import functions as fn
import direct
from rational import row, W
from copy import deepcopy

origin = deepcopy(lp.alpha)


def install(label=32, root=Path("."), source="rational.json"):
    out = root / "certificates"
    out.mkdir(exist_ok=True)
    data = json.loads(Path(source).read_text())
    eps = row(label)
    for l, k in enumerate([lp.d, lp.e]):
        K = QuadraticField(k, "r")
        r = K.gen()
        lp.alpha[l] = [[x * t for x in v] for v, t in zip(origin[l], eps)]
        alpha = lp.alpha_at(l, r)
        assert alpha[4] == prod(alpha[:4])
        for i, E in enumerate(data):
            A = json.loads((lp.DATA / f"new{l}{i}.json").read_text())
            for m, p, q, d, c in E["factors"]:
                p, q, d, c = QQ(p), QQ(q), ZZ(d), ZZ(c)
                assert p * p - d * q * q == c
                h = lcm(p.denominator(), q.denominator())
                assert gcd([h, ZZ(h * p), ZZ(h * q)]) == 1
                for a in [c, d]:
                    for s in lp.S:
                        a = a.prime_to_m_part(s) if not a % s else a
                    assert abs(a) == 1
                A["factors"].append([m, [str(p), "0"], [str(q), "0"], str(d)])
            A["scale"] = [
                [str(QQ(z) * QQ(s)) for z in v] for v, s in zip(A["scale"], E["scales"])
            ]
            ar = [(QQ(x) + r * QQ(y)) ** 2 for x, y in A["scale"]]
            js = [j for j in range(5) if i != j]
            for m, p, q, d in A["factors"]:
                lam = (QQ(p[0]) + QQ(p[1]) * r) ** 2 - QQ(d) * (
                    QQ(q[0]) + QQ(q[1]) * r
                ) ** 2
                assert (
                    QQ(d) / prod(W[i] - W[j] for b, j in enumerate(js) if m >> b & 1)
                ).is_square()
                for b in range(4):
                    if m >> b & 1:
                        ar[b] *= lam
            assert ar == [alpha[i] * alpha[j] for j in js]
            (out / f"new{l}{i}.json").write_text(json.dumps(A))
    fn.DATA = out
    direct.DATA = out
    fn.fac.update({(l, i): fn.getfac(l, i) for l in range(2) for i in range(4)})


if __name__ == "__main__":
    install()
    from precompute import one, small

    ns = {}
    places = {}
    for p in [0] + small:
        a, b = one(p)
        places[str(p)] = a
        ns[str(p)] = b
    json.dump(dict(places=places, norms=ns), open("local.json", "w"))
    old = lp.T / "higher3457"
    aux = json.loads((old / "aux.json").read_text())
    json.dump(aux, open("aux.json", "w"))
    json.dump({}, open("extra.json", "w"))
    n0 = json.loads((old / "local.json").read_text())["norms"]
    for p, values in ns.items():
        for j, t in enumerate(values):
            old = n0[p][j]
            assert t == old if p == "0" else t[0] == old[0]
    print("Shifted charts: signs and valuation parities agree at all 77 places.")
