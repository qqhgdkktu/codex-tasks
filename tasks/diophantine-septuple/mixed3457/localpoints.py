"""Local Mumford coordinates (b,c,u,v) mean (X^2-bX+c,uX+v)."""

import itertools
import json
from pathlib import Path

from sage.all import (
    AA,
    GF,
    QQ,
    ZZ,
    PolynomialRing,
    Qp,
    matrix,
    prod,
    vector,
)

T = Path(__file__).resolve().parents[1]
DATA = T / "mixed3457" / "certificates"
crt = json.loads((T / "unbounded/genus2/certificates/fast_cert.json").read_text())
W = list(map(ZZ, crt["curve"]["quintic_roots"]))
S = list(map(ZZ, crt["selmer"]["support"]))
basis = crt["selmer"]["basis"]
source = json.loads((T / "rank3457/quadratic/aligned.json").read_text())
d, e = ZZ(source["d"]), ZZ(source["e"])
B = json.loads((DATA / "bridge.json").read_text())
shift = json.loads((DATA / "shift.json").read_text())
alpha = [[list(map(QQ, v)) for v in item["alpha"]] for item in B["points"]]


def alpha_at(l, r):
    return [a + r * b for a, b in [(v[0], v[1 + l]) for v in alpha[l]]]


def pt_at(l, r):
    def cv(v):
        return QQ(v[0]) + QQ(v[1 + l]) * r

    P = B["points"][l]
    return (-cv(P["u"][1]), cv(P["u"][0]), cv(P["v"][1]), cv(P["v"][0]))


def loadbridge(r, s, inv=False):
    def cv(v):
        return QQ(v[0]) + QQ(v[1]) * r + QQ(v[2]) * s + QQ(v[3]) * r * s

    h = -cv(B["u"][1]), cv(B["u"][0]), cv(B["v"][1]), cv(B["v"][0])
    eta = list(map(cv, B["scale"]))
    if inv:
        eta = [U(h, w) / z for w, z in zip(W, eta)]
        h = h[0], h[1], -h[2], -h[3]
    return h, eta


def U(H, w):
    return w * w - H[0] * w + H[1]


def prod2(a, b, c, d, x, y):
    return (a * c * x + a * d + b * c, b * d - y * a * c)


def nrm(H):
    b, c, u, v = H
    return u * (u * c + v * b) + v * v


def fvalue(w):
    return prod(w - x for x in W)


def remF(b, c):
    u, v = 0, 1
    for w in W:
        u, v = u * (b - w) + v, -u * c - v * w
    return u, v


def div2(x, y, u, v, b, c):
    n = u * (u * c + v * b) + v * v
    return (v * x - u * y) / n, (x * u * c + y * (b * u + v)) / n


def zero(x):
    return x.contains_zero() if hasattr(x, "contains_zero") else x == 0


def check(H):
    b, c, u, v = H
    s, t = remF(b, c)
    l, m = prod2(u, v, u, v, b, c)
    assert zero(l - s) and zero(m - t)


def trans(H, Z, H2, eta):
    """Translate a pair by the certified divisor, carrying all five roots."""
    b, c, u, v = H
    y, z, k, t = H2
    l, m = div2(k - u, t - v, y - b, c - z, y, z)
    a = m - b * l
    q = u + c * l - b * m
    r = v + c * m
    bb = -(2 * l * a - 1) / (l * l) - b - y
    cc = (a * a + 2 * l * q + sum(W)) / (l * l) - c - z - b * y - (b + y) * bb
    uu = -(l * (bb * bb - cc) + a * bb + q)
    vv = -(r - (l * bb + a) * cc)
    X = (bb, cc, uu, vv)
    check(X)
    zs = [
        j * o * (((l * w + a) * w + q) * w + r) / (l * U(H, w) * U(H2, w))
        for w, j, o in zip(W, Z, eta)
    ]
    return X, zs


def ptadd(P, w, h):
    b, c, u, v = P
    k = (h - u * w - v) / U(P, w)
    a = u - b * k
    r = v + c * k
    bb = sum(W) + k * k - b - w
    cc = f3 - 2 * k * a - c - b * w - (b + w) * bb
    uu = -a - k * bb
    vv = k * cc - r
    H = (bb, cc, uu, vv)
    check(H)
    return H


f3 = sum(w * z for w, z in itertools.combinations(W, 2))


def coords(H, A):
    z = [(U(H, w) / x).sqrt() for w, x in zip(W, A[:-1])]
    z.append(nrm(H) / A[-1] / prod(z))
    return z


def test(H, Z, A):
    assert all(zero(z * z * a - U(H, w)) for z, a, w in zip(Z, A, W))
    assert zero(prod(Z) * A[-1] - nrm(H))


def addpts(pts):
    (w, h), (z, g) = pts[:2]
    u = (g - h) / (z - w)
    P = (w + z, w * z, u, h - u * w)
    check(P)
    for q in pts[2:]:
        P = ptadd(P, *q)
    return P


def pointmask(p, k, x):
    h = [x - w if x != w else prod(w - z for z in W if z != w) for w in W]
    return h


def bits(F, x):
    if "Interval" in str(F):
        return [int(x < 0)]
    x = F(x)
    v = x.valuation()
    y = x.unit_part()
    if F.prime() != 2:
        return [int(v % 2), int(not y.is_square())]
    a = int(y.residue(3)) % 8
    return [int(v % 2), int(a in [3, 7]), int(a in [3, 5])]


def mask(F, A):
    return vector(GF(2), [b for x in A[:4] for b in bits(F, x)])


def reps(p, F):
    res = [ZZ(v["w"]) for v in crt["selmer"]["local_witnesses"] if int(v["place"]) == p]
    if p in [317, 353, 433, 887]:
        res = W[:4]
        for x in range(1, 1000):
            if not F(fvalue(x)).is_square():
                continue
            if x in W:
                continue
            res.append(ZZ(x))
            if (
                matrix([mask(F, pointmask(p, i, x)) for i, x in enumerate(res)]).rank()
                == 4
            ):
                break
    return res


def shiftpts(p, F, res, idx=0):
    pts = []
    for i, z in enumerate(res):
        z = F(z)
        if (int(z.center()) if not p else z) in W:
            pts.append((z, F(0)))
        else:
            pts.append((z, F(fvalue(z)).sqrt()))
    return pts


def basispts(F, p, As, rep):
    cols = matrix([mask(F, pointmask(p, i, x)) for i, x in enumerate(rep)])
    co = cols.solve_left(mask(F, As))
    return [u for j, u in enumerate(rep) if co[j]]


def points(p, F, extra=0):
    if p == 0:
        for i in range(1 + extra, 20 + extra):
            yield F(i), F(fvalue(i)).sqrt()
    else:
        j = 1 + extra
        while True:
            w = F(j)
            j += 1
            h = fvalue(w)
            if h and h.is_square():
                yield w, h.sqrt()


def splitpoint(p, F, A, extra=0):
    """Add local image representatives and twice a smooth auxiliary divisor."""
    rep = basispts(F, p, A, reps(p, F))
    pts = shiftpts(p, F, rep)
    smooth = points(p, F, extra)
    a = next(smooth)
    b = next(smooth)
    if not pts:
        c = next(smooth)
        pts = [a, b, c, a, b, c]
    else:
        pts = [a, b] + pts + [a, b]
    for j, v in enumerate(pts):
        if v[0] in [t[0] for t in pts[:j]] and j < 2 + len(rep):
            return splitpoint(p, F, A, extra + 5)
    H = addpts(pts)
    z = coords(H, A)
    test(H, z, A)
    return H, z


def dual(p, F, N):
    if p == 0 or F(N).is_square():
        return F, F(N).sqrt()
    x = PolynomialRing(F, "y").gen()
    m = int(p == 2 and N % 2 == 1)
    L = F.extension((x + m) ** 2 - N, names="a")
    return L, L.gen() + m


def oddpoint(p, prec=70, extra=0):
    F = Qp(p, prec) if p else AA
    (K1, r), (K2, s) = [dual(p, F, n) for n in [d, e]]
    inv = K1 != F
    assert K1 == F or K2 == F
    l = int(inv)
    M, a, j, b0 = (K1, s, 0, r) if inv else (K2, r, 1, s)
    Y, Z = splitpoint(p, F, alpha_at(l, a), extra)
    out = [(l, a, Y, Z)]
    for b in [b0, -b0] if M == F else [b0]:
        h, eta = loadbridge(b, a, True) if inv else loadbridge(a, b, False)
        H, T0 = trans(Y, Z, h, eta)
        test(H, T0, alpha_at(j, b))
        out.append((j, b, H, T0))
        h, eta = loadbridge(b, -a, False) if inv else loadbridge(-a, b, True)
        G, t0 = trans(H, T0, h, eta)
        test(G, t0, alpha_at(l, -a))
        if M != F:

            def ret(x):
                L = x.polynomial()
                assert L[1] == 0
                return L[0]

            G = tuple(map(ret, G))
            t0 = list(map(ret, t0))
        if b == b0:
            out.append((l, -a, G, t0))
        else:
            assert G == out[2][2] and t0 == out[2][3]
    return out
