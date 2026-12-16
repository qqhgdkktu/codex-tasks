"""Coherent X points from the signed transition formulas."""

import json
import os
from functools import lru_cache
from pathlib import Path
from zipfile import ZipFile

import functions as fn
import localpoints as lp
from direct import fw
from functions import Cube, gens, mul, subset
from localpoints import U, W, nrm, zero
from models import basepoint
from rational import row
from sage.all import QQ, ZZ, lcm, matrix, prod

import local_lift as ll
from marks import CHARTS, shiftdata

T = Path(os.environ["T"])
six = T / "sixteen3457/data"
rd = lambda path: json.loads(Path(path).read_text())
sol = rd(six / "solution.json")["coeff"]
co = rd(six / "aligned.json")
fac = rd(six / "factors.json")
origin = fn.fac.copy()
rhos = {int(m): [[QQ(z) for z in q] for bit, q in c] for m, c in rd("rho.json").items()}
rbase = [[[QQ(z) for z in q] for q in c] for c in rd("rho-base.json")]
shifts = {m: shiftdata(m) for l, m in CHARTS}
labs = {m: row(m) for m in [32] + list(shifts)}
E0 = QQ(lp.crt["curve"]["P0_W"])
Yref, Bref = basepoint()
F0 = lp.fvalue(E0).sqrt()
vref = sum(prod(E0 - z for z in W if z != w) for w in W) / (2 * F0)
# Leading h of the tangent through 2D0 from direct interpolation.
Y2, bet = ll.tangent((2 * E0, E0**2, vref, F0 - E0 * vref))
assert Y2 == Yref and bet == Bref
b, c, u, v = 2 * E0, E0**2, vref, F0 - E0 * vref
p = b - ll.s1
q = ll.s2 + b * p - c
t = -ll.s3 - u * u + b * q - c * p
h0 = lp.div2(b * b - c + b * p + q, t - c * (b + p), 2 * u, 2 * v, b, c)[0]
r0 = [h0 * (Yref[0] - 2 * w + 2 * a) ** 2 * (w - E0) for w, a in zip(W, Bref)]
diffs = sorted({w - z for w in W[:4] for z in W if z != w})
der = [prod(w - z for z in W if z != w) for w in W]
primes = [0] + list(map(int, rd(six / "midnorm.json")["P"][1:181]))
OLD = {0, *map(int, ll.small)}


def goodreps(p, F):
    rows = []
    basis = []
    for x in range(500, 500 + p):
        h = F(lp.fvalue(x))
        if not h or not h.is_square():
            continue
        t = lp.mask(F, lp.pointmask(p, 0, x))
        if matrix(rows + [t]).rank() > len(rows):
            rows.append(t)
            basis.append(ZZ(x))
        if len(rows) == 4:
            return basis
    raise ValueError(f"ran out at {p}")


original_reps = lp.reps
models = {}
with ZipFile(six / "models.zip") as ar:
    for l, m in CHARTS:
        models[m] = [
            [[QQ(a), QQ(b)] for a, b in c] for c in json.loads(ar.read(f"{m}.json"))
        ]


@lru_cache(None)
def params(l, m, i):
    den, dd, ff, sc = origin[l, i]
    f = fac[str(m)][i]
    sc = [(x * QQ(v), y * QQ(v)) for (x, y), v in zip(sc, f["scales"])]
    ff = ff[:]
    for o, x, y, g, _ in f["factors"]:
        a, b = QQ(x), QQ(y)
        den *= lcm(a.denominator(), b.denominator())
        ff.append((o, a, 0, b * (QQ(g) / prod(subset(dd, o))).sqrt(), 0))
    return den, dd, ff, sc


def mon(A, one):
    v = [one]
    for z in A:
        v.extend([x * z for x in v])
    return v


def ground(z):
    assert all(zero(c) for k, c in z.v.items() if k)
    assert not zero(z.v[0])
    return z.v[0]


def half(Y, beta):
    """Solve the first two Lagrange coefficient equations for the Mumford half."""
    b, c, u, v = Y
    h = [a / d for a, d in zip(beta, der)]
    s = []
    for k in range(7):
        s.append(sum(h))
        h = [z * w for z, w in zip(h, W)]
    det = s[1] * s[1] - s[0] * s[2]
    B = (s[1] * s[2] + s[0] * (1 - s[3])) / det
    C = (s[1] * (1 - s[3]) + s[2] * s[2]) / det
    a0, a1, a2 = [s[k + 2] - B * s[k + 1] + C * s[k] for k in range(2, 5)]
    g2 = a0 - ll.s1
    g1 = a1 - a0 * ll.s1 + ll.s2
    g0 = a2 - a1 * ll.s1 + a0 * ll.s2 - ll.s3
    # h=-V/(g mod U).
    hh = -(g1 + g2 * b + b * b - c).inv() * u
    assert (hh * (g0 - g2 * c - b * c) + v).zero()
    R = (B, C, hh * (g1 + g2 * B + B * B - C), hh * (g0 - g2 * C - B * C))
    for w, z in zip(W, beta):
        assert (U(R, w) * z - (((g2 + w) * w + g1) * w + g0)).zero()
    ts = [a * 2 + b - 2 * w for w, a in zip(W, beta)]
    return R, [a * a * hh for a in ts]


def addition(R, S, M):
    """Signed addition factors at the four branch points."""
    b, c, u, v = R
    y, z, k, t = S
    l, m = lp.div2(k - u, t - v, y - b, c - z, y, z)
    a = m - b * l
    q = u + c * l - b * m
    r = v + c * m
    vals = [(((l * w + a) * w + q) * w + r) / (l * U(R, w) * U(S, w)) for w in W[:4]]
    assert all(
        (val * val * U(R, w) * U(S, w) - U(M, w)).zero() for val, w in zip(vals, W)
    )
    return vals


def rad(l, m, r):
    return [z * a / b for z, a, b in zip(lp.alpha_at(l, r), labs[m], labs[32])]


def mark(pt, m):
    l, r, Y, z = pt
    D, eta = shifts[m]
    H, Z = lp.trans(Y, z, D, eta)
    lp.test(H, Z, rad(l, m, r))
    return (l, r, H, Z)


def mat(g, be, Y, one):
    """Recover t_i and A, using the product modulo the Mumford quadratic."""
    b, c, u, v = Y
    t = [q * 2 + b - 2 * w for q, w in zip(be, W)]
    h, k = one * 0, one
    for w, q in zip(W, be):
        h, k = h * (q + (b - w)) + k, k * (q - w) - h * c
    A = (k * (b * u + v) + h * (u * c)) / nrm(Y)
    assert (A * A - mul(t, one)).zero()
    return t, A


def projection(i, ar, R, be, Y, t, A, one, params0, sz):
    # parameters contain (kappa, B_j evaluated at all signs) via efficient factor grouping
    X, kk = params0
    b, c, _u, _v = Y
    delta = b * b - 4 * c
    js = [j for j in range(5) if i != j]
    dd = [W[i] - W[j] for j in js]
    mu = [ar[i] * ar[j] for j in js]
    H = t[i] * mul([be[i] + be[j] - d for j, d in zip(js, dd)], one)
    iw = [one]
    C = [one]
    A1 = [A]
    for m in range(1, 16):
        j = (m & -m).bit_length() - 1
        q = m ^ (1 << j)
        k = js[j]
        iw.append(iw[q] * X[j, q] / mu[j])
        ti = 1 if not q.bit_count() % 2 else -1
        tk = ti if not (q >> j & 1) else -ti
        v0 = be[i] * ti
        w0 = be[k] * tk
        ta = v0 * 2 + b - 2 * W[i]
        tb = w0 * 2 + b - 2 * W[k]
        ell = v0 + w0 - dd[j]
        C.append(C[q] * R[j] * A1[q] * delta / (ta * ta * ta * tb * ell))
        A1.append(tb * (delta * delta) / A1[q])
    sv = sum(x * y for x, y in zip(fw(C), iw))
    s1 = sum(iw)
    C0 = kk * sz / iw[15] / 16
    G = H * C0 * sv * sv
    return G, sv, s1, iw, C0 * s1 * s1


def lut(rows, sc, one):
    # For each edge of ascending bit path exactly these signs are needed.
    X = {(j, q): one * sc[j] for j in range(4) for q in range(0, 16, 2 << j)}
    kap = one
    for o, x, y in rows:
        pos = x + y
        neg = x - y
        if not int(o).bit_count() % 2:
            kap = kap * pos
        for (j, q), value in X.items():
            if o >> j & 1:
                X[j, q] = value * (neg if (o & q).bit_count() % 2 else pos)
    return X, kap.inv()


class Space:
    def __init__(self, L, p, pts):
        self.L = L
        self.p = p
        A = []
        for pt, m in pts:
            l, r, _Y, _z = pt
            A += list(map(L, rad(l, m, r)[:4]))
        roots, D = gens(L, A + list(map(L, diffs)), p == 0)
        self.D = D
        self.one = Cube(D, L(1))
        self.dr = dict(zip(diffs, roots[len(A) :]))
        self.ar = [roots[i : i + 4] for i in range(0, len(A), 4)]
        for a in self.ar:
            a.append(mul(a, self.one))
        self.pts = pts

    def chart(self, idx):
        pt, m = self.pts[idx]
        l, r, Y, z = pt
        r = self.L(r)
        YY = tuple(map(self.L, Y))
        ar = self.ar[idx]
        be = [a * self.L(t) for a, t in zip(ar, z)]
        R, t2 = half(YY, be)
        t, A = mat(None, be, YY, self.one)
        vals = []
        for i in range(4):
            den, dd, ff, sc = params(l, m, i)
            lam = ll.lam(l, i, r) * (1 if m == 32 else ZZ(co[str(m)]["ratio"][i]))
            dr = [self.dr[d] for d in dd]
            basis = mon(dr, self.one)
            X = lut(
                [
                    (o, self.one * (a + b * r), basis[o] * (c + d * r))
                    for o, a, b, c, d in ff
                ],
                [a + b * r for a, b in sc],
                self.one,
            )
            G, sv, s1, iw, C = projection(
                i, ar, dr, be, YY, t, A, self.one, X, den / lam
            )
            g = ground(G)
            assert (t2[i] * t2[i] * U(R, W[i]) * C * sv * sv - G * s1 * s1).zero()
            vals.append((g, sv, s1, iw, C))
        return R, t2, vals


def crossing(S, x, y, m):
    # x = source, y = target. Return four multipliers.
    a, b = S.pts[x][0], S.pts[y][0]
    if m == 32:
        r, s = S.L(a[1]), S.L(b[1])
        D, eta = lp.loadbridge(r, s)
        rho = [[g + h * r + j * s + k * r * s for g, h, j, k in row0] for row0 in rbase]
    else:
        D, eta = shifts[m]
        rho = rhos[m]
    D = list(map(S.L, D))
    roots = [u / v for u, v in zip(S.ar[y], S.ar[x])]
    basis = mon(roots[:4], S.one)
    bt = [t * S.L(v) for t, v in zip(roots, eta)]
    T, t2 = half(D, bt)
    R, tr, X = S.data[x]
    M, tm, Y = S.data[y]
    add = addition(R, T, M)
    out = []
    for i in range(4):
        g, sv, _s1, iw, _C = X[i]
        h, tv, _ts1, jw, _F = Y[i]
        ro = sum(a * b for a, b in zip(basis, rho[i]))
        st = sum(a / b for a, b in zip(jw, iw))
        ratio = ro * 4 * tv * tm[i] * add[i] / (sv * st * tr[i] * t2[i])
        z = ground(ratio)
        assert zero(z * z * g - h)
        if S.p:
            assert z.precision_relative() > 8
        out.append(z)
    return out


def points_at(p, high):
    if p == 0:
        return ll.realpoints(14400 if high else 7200)
    if p == 2:
        return ll.dyadic(1010 if high else 760)
    if p not in primes:
        return lp.oddpoint(p, 75 if high else 55)
    return lp.oddpoint(p, (260 if p < 17 else 154) + (43 if high else 0))


def mainpts(p, high):
    ll.pts0 = lambda x: points_at(x, high)
    lp.reps = original_reps if p in OLD else goodreps
    _rep, pts = ll.shifted(p, None)
    return pts


def project_base(p, pts):
    # Build one system for all embeddings in the common quadratic completion.
    L = pts[0][1].parent()
    if p:
        for t in pts:
            if t[1].parent().degree() > 1:
                L = t[1].parent()
    S = Space(L, p, [(pt, 32) for pt in pts])
    S.data = [S.chart(i) for i in range(len(pts))]
    res = [None] * len(pts)
    res[0] = [x[0].sqrt() for x in S.data[0][2]]
    for j, pt in enumerate(pts[1:], 1):
        k = next(n for n, other in enumerate(pts[:j]) if other[0] != pt[0])
        r = (
            crossing(S, k, j, 32)
            if pts[k][0] == 0
            else [1 / x for x in crossing(S, j, k, 32)]
        )
        res[j] = [x * y for x, y in zip(res[k], r)]
    # Check the only unused edge in the two by two split diagram as well.
    if len(pts) == 4:
        x, y = (2, 3) if pts[2][0] == 0 else (3, 2)
        test = crossing(S, x, y, 32)
        for a, b, h in zip(res[x], res[y], test):
            assert zero(a * h - b) and not zero(a * h + b)
    out = []
    for v, t, (_, _, c) in zip(res, pts, S.data):
        if t[1].parent() != L:
            assert all(zero(x.polynomial()[1]) for x in v)
            v = [x.polynomial()[0] for x in v]
        assert all(zero(x * x - y[0]) for x, y in zip(v, c))
        out.append(v)
    return out


def chartpoints(p, pt, wv, selected=None):
    """Transport the four W roots and convert them to the marked R,Z model."""
    l, r, _Y, _z = pt
    ms = [m for ll0, m in CHARTS if ll0 == l and (selected is None or m in selected)]
    if not ms:
        return {}
    S = Space(r.parent(), p, [(pt, 32)] + [(mark(pt, m), m) for m in ms])
    S.data = [S.chart(i) for i in range(len(S.pts))]
    assert all(zero(x * x - y[0]) for x, y in zip(wv, S.data[0][2]))
    ret = {}
    for j, m in enumerate(ms, 1):
        ratio = crossing(S, 0, j, m)
        wm = [x * y for x, y in zip(wv, ratio)]
        R, t2, vv = S.data[j]
        ar = S.ar[j]
        em = mon(ar[:4], S.one)
        gamma = [
            sum(a * (b + c * r) for a, (b, c) in zip(em, row)) for row in models[m]
        ]
        Z = []
        for i, (g, sv, s1, iw, C) in enumerate(vv):
            assert zero(wm[i] * wm[i] - g)
            assert (gamma[i] - C * (r0[i] ** 2)).zero()
            h = s1 * (wm[i] * r0[i]) / (sv * t2[i] * gamma[i])
            assert (h * h * gamma[i] - U(R, W[i])).zero()
            Z.append(h)
        gamma.append(mul(gamma, S.one))
        Z.append(nrm(R) / (gamma[4] * mul(Z, S.one)))
        assert (Z[4] * Z[4] * gamma[4] - U(R, W[4])).zero()
        ids = sorted({next(iter(v.v)) for v in em})

        def trim(c, ids=ids):
            assert all(zero(x) for i, x in c.v.items() if i not in ids)
            return Cube(S.D, {i: x for i, x in c.v.items() if i in ids})

        R = list(map(trim, R))
        Z = list(map(trim, Z))
        ret[m] = (wm, ar, R, Z, gamma, ids)
    return ret


def branch(p, pt):
    l, r = pt[:2]
    K = r.parent()
    if not p:
        return int(r < 0)
    return int(K.degree() == 1 and r != K([lp.d, lp.e][l]).sqrt())


def solvepoint(p, requests, high):
    pts = mainpts(p, high)
    if p == 2:
        wv = [[ll.ev(pt, i, p, True).sqrt() for i in range(4)] for pt in pts]
    else:
        wv = project_base(p, pts)
    vals = []
    for pt, w in zip(pts, wv):
        _l, _r = pt[:2]
        sel = (
            None if p in primes else {m for m, b, idx in requests if b == branch(p, pt)}
        )
        allvals = chartpoints(p, pt, w, sel)
        vals.append(
            {
                m: v
                for m, v in allvals.items()
                if (m, branch(p, pt)) in {(u, b) for u, b, idx in requests}
            }
        )
    assert sum(map(len, vals)) == len(requests)
    return pts, wv, vals
