"""Align one quartic norm witness with all three outstanding quadratic characters."""

from sage.all import (
    ZZ,
    QQ,
    GF,
    vector,
    matrix,
    pari,
    diagonal_matrix,
    gcd,
    lcm,
    QuadraticField,
    Qp,
    RealIntervalField,
)
from localpoints import d, e, alpha_at, dual
from rational import row
from midnorm import base
from midextended import extension, choose_q
from direct import oddhs, ph
import json


def outside(n):
    n = abs(n)
    assert n
    for p in base[1:]:
        if not n % p:
            n = n.prime_to_m_part(p)
    return n


def adjustlattice(k, K, a, x, y):
    # At all primes off base, represent the ideal (x)+(y)*sqrt((a)).
    D = lcm(QQ(a[0]).denominator(), QQ(a[1]).denominator())
    A = a * D**2
    g = gcd(ZZ(A[0]), ZZ(A[1]))
    C = A / g
    u = outside(g).sqrt()
    n = outside(ZZ(C.norm())).sqrt()
    assert u in ZZ and n in ZZ
    h = [x, y * u * n / D, y * u * C / D]
    r = K.gen()
    M = matrix(QQ, [[z[0], z[1]] for q in h for z in [q, r * q]])
    L = M.denominator()
    B = matrix(ZZ, L * M).hermite_form(include_zero_rows=False)
    assert B.nrows() == 2
    t = abs(B.det())
    G = matrix(ZZ, B * diagonal_matrix(ZZ, [1, -k]) * B.transpose() / t)
    assert G.det() == -k
    return B, L, t, G


def preadjust(k, K, a, x, y):
    B, L, t, G = adjustlattice(k, K, a, x, y)
    f = choose_q(k)(t)
    M = matrix(ZZ, 3, 3)
    M[:2, :2] = G
    M[2, 2] = -f
    F = matrix(ZZ, list(abs(M.det()).factor()))
    v = vector(ZZ, pari.qfsolve([M, F]))
    assert v[2] and not v * M * v and gcd(v.list()) == 1
    w = B.transpose() * v[:2]
    h = (w[0] + K.gen() * w[1]) / L
    assert h.norm() * L**2 == f * t * v[2] ** 2
    return h, [str(f)] + list(map(str, v))


def getroot(K, m, j, coord=0):
    x, y = json.load(open(f"quadratic/{m}-{j}-{coord}.json"))

    def im(z):
        return QQ(z[0]) + K.gen() * QQ(z[1])

    return im(x), im(y)


def num(x, r):
    return QQ(x[0]) + r * QQ(x[1])


def hs(t, b, p, l):
    if not p:
        assert not t.contains_zero() and not b.contains_zero()
        return int(t < 0 and b < 0)
    assert min(t.precision_relative(), b.precision_relative()) > 10
    return int((ph(t, b, l) if p == 2 else oddhs(t, b)) == -1)


def conditions(l, m, K, al, vals, bs):
    MAT = []
    RHS = []
    for p in [0] + base[1:]:
        k = (d, e)[l]
        if p == 0:
            L = F = RealIntervalField(20000)
            r = F(k).sqrt()
        else:
            F = Qp(p, 300 if p < 7 else 90)
            L, r = dual(p, F, k)
        for t in [r, -r] if L == F else [r]:
            A = [num(a, t) for a in al]
            if (not p and A[0] < 0) or (p and not A[0].is_square()):
                continue
            u = A[0].sqrt()
            if all((q > 0 if not p else q.is_square()) for q in A[1:]):
                continue
            rs = [num(a, t) * (num(x, t) + num(y, t) * u) for a, x, y in vals]
            X = [x + y * t for x, y, c, z in bs]
            for b in A[1:]:
                if b > 0 if not p else b.is_square():
                    continue
                RHS.append([hs(w, b, p, l) for w in rs])
                MAT.append([hs(w, b, p, l) for w in X])
    F = GF(2)
    return matrix(F, MAT), matrix(F, RHS)


def run():
    data = json.load(open("midnorm.json"))
    raw = json.load(open("primes.json"))
    bs = extension(list(map(ZZ, data["P"])), raw)
    output = {}
    for section in data["charts"]:
        l, m = section["l"], section["m"]
        k = (d, e)[l]
        K = QuadraticField(k, "r")
        al = [v * w for v, w in zip(alpha_at(l, K.gen())[:4], row(m)[:4])]
        vals = []
        pre = []
        for j, g in enumerate(section["items"]):
            x, y = getroot(K, m, j)
            b = ZZ(g["x"]) + ZZ(g["y"]) * K.gen()
            assert x * x - al[0] * y * y == b
            t, cert = preadjust(k, K, al[0], x, y)
            vals.append((t, x, y))
            pre.append(cert)
        A, B = conditions(l, m, K, al, vals, bs[m])
        print(l, m, A.nrows(), A.ncols(), A.rank(), A.augment(B).rank(), flush=True)
        z = A.solve_right(B)
        assert A * z == B
        pieces = []
        for i, col in enumerate(z.columns()):
            sel = [list(map(str, v)) for v, j in zip(bs[m], col) if j]
            pieces.append(dict(pre=pre[i], terms=sel))
        output[str(m)] = pieces
    json.dump(output, open("quartic.json", "w"))


if __name__ == "__main__":
    pari.allocatemem(128000000)
    run()
