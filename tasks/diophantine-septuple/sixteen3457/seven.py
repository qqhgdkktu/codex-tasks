"""Generate and check the marked local two-covering classes over all seven fields."""

from sage.all import (
    ZZ,
    QQ,
    QuadraticField,
    prod,
    kronecker_symbol,
    prime_range,
    GF,
    matrix,
    Qp,
)
from marks import CHARTS, charts, apply, lp
from models import basepoint, proj, H, pair, N
from functions import prodm, evaluate
from direct import direct
import json
from pathlib import Path
import sys


def verify(l, m, data, Y, beta, coeff):
    k = (lp.d, lp.e)[l]
    bits = []
    rec = []
    for p in prime_range(20011, 100000):
        if kronecker_symbol(k, p) != 1:
            continue
        F = Qp(p, 75)
        r0 = F(k).sqrt()
        for r in [r0, -r0]:
            alpha = lp.alpha_at(l, r)
            if not all(t.is_square() and t.valuation() == 0 for t in alpha):
                continue
            roots = [t.sqrt() for t in alpha[:4]]
            roots.append(prod(roots))
            z = [q / v for q, v in zip(beta, roots)]
            lp.test(Y, z, alpha)
            pt = (l, r, tuple(map(F, Y)), z)
            row = []
            for i, vals in enumerate(data):
                A = sum(
                    (QQ(x) + r * QQ(y)) * prodm(roots, a)
                    for a, (x, y) in enumerate(vals)
                )
                c, x, y, h, B = map(ZZ, N[4 * l + i])
                lam = (x + y * r) * B * ZZ(coeff[i])
                a = evaluate(pt, i)
                b = direct(pt, i)
                assert all(t and t.precision_relative() > 10 for t in (a, b, lam, A))
                assert (a / (A * lam)).is_square() and (b / (A * lam)).is_square()
                row.append(int(not A.is_square()))
            bits.append(row)
            rec.append([int(p), int(r.residue(1)), row])
        if matrix(GF(2), bits).rank() == 4:
            break
    print(l, m, "points", len(bits), "rank", matrix(GF(2), bits).rank(), flush=True)
    assert matrix(GF(2), bits).rank() == 4
    return rec


def run(check=False):
    st = charts()
    Y, beta = basepoint()
    co = json.load(open("aligned.json"))
    res = {}
    for l, m in CHARTS:
        apply(st, m)
        k = (lp.d, lp.e)[l]
        K = QuadraticField(k, "r")
        al = lp.alpha_at(l, K.gen())
        vals = []
        coeff = co[str(m)]["coeff"]
        path = Path(f"marks/{m}/models.json")
        if not check:
            for i in range(4):
                c, x, y, z, B = map(ZZ, N[4 * l + i])
                lam = (x + y * K.gen()) * B * ZZ(coeff[i])
                q, den = proj(l, i, k, K, al)
                alpha8 = [H(i, Y, beta) * a * den / lam for a in q]
                assert all(alpha8)
                vals.append(list(map(pair, alpha8)))
            json.dump(vals, open(path, "w"))
        res[str(m)] = verify(l, m, json.load(open(path)), Y, beta, coeff)
    if check:
        assert res == json.load(open("specialization.json"))
    else:
        json.dump(res, open("specialization.json", "w"))


if __name__ == "__main__":
    run(len(sys.argv) > 1)
