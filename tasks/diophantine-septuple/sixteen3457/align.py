"""Align all square classes on the seven charts with the selected shifted lift."""

import json
from marks import CHARTS
from sage.all import ZZ, Qp, prod, GF, matrix, vector
from localpoints import dual, bits, d, e
from pairing import small
from solve import sig


def test_ratio(p, row, other, k):
    if p == 0:
        signs = [int(x != y) for x, y in zip(row, other)]
        return [[int(q < 0) for q in P]], [signs]
    F = Qp(p, 40)
    K, r = dual(p, F, k)

    def packed(v):
        if p == 2:
            return (K(v[1]) + K.gen() * v[2]) * K.uniformizer() ** v[0]
        if K != F:
            return v
        return F(v[1]) * p ** v[0]

    if p != 2 and K != F:
        assert all(x[1] == y[1] for x, y in zip(row, other))
        return [[int(q.valuation(p) % 2) for q in P]], [
            [x[0] ^ y[0] for x, y in zip(row, other)]
        ]
    xvals = []
    for x, y in zip(row, other):
        h = packed(x) * packed(y)
        if p == 2:
            r = next(j for j in [1, -1, 5, -5, 2, -2, 10, -10] if (h * j).is_square())
            xvals.append(bits(F, r))
        else:
            xvals.append(bits(F, h))
    T = GF(2)
    U = matrix(T, [bits(F, k)]).right_kernel().basis_matrix()
    H = U * matrix(T, [bits(F, q) for q in P]).transpose()
    V = U * matrix(T, xvals).transpose()
    return H.rows(), V.rows()


def run(second=False):
    global P
    src = json.load(open("local2.json" if second else "local.json"))["places"]
    tgt = json.load(open("transport2.json" if second else "transport.json"))["places"]
    known = json.load(open("solution.json"))["coeff"]
    out = {}
    for l, m in CHARTS:
        P = sig[l]
        k = (d, e)[l]
        L = []
        R = []
        for p in [0] + small:
            original = {t: r for f, t, r in src[str(p)] if f == l}
            for f, t, r in tgt[str(m)][str(p)]:
                assert f == l
                h, w = test_ratio(p, r, original[t], k)
                L.extend(h)
                R.extend(w)
        A = matrix(GF(2), L)
        B = matrix(GF(2), R)
        assert A.rank() == A.augment(B).rank() == len(P) - 1
        z = A.solve_right(B)
        assert A * z == B
        assert (A * vector(GF(2), [int(p > 0 and k % p == 0) for p in P])).is_zero()
        factors = [ZZ(prod(p for p, b in zip(P, v) if b)) for v in z.columns()]
        vals = [int(a * h) for a, h in zip(factors, known[4 * l : 4 * l + 4])]
        out[str(m)] = dict(coeff=vals, ratio=list(map(int, factors)))
        print(
            l,
            m,
            A.nrows(),
            len(P),
            A.rank(),
            A.augment(B).rank(),
            [int(x.nbits()) for x in factors],
            flush=True,
        )
    if second:
        assert out == json.load(open("aligned.json"))
    else:
        json.dump(out, open("aligned.json", "w"))


if __name__ == "__main__":
    import sys

    run(len(sys.argv) > 1)
