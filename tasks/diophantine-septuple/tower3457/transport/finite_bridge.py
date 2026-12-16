"""Finite field tests of the exact shifted eight-cover transitions."""

import json
import math
from pathlib import Path

import functions as fn
import localpoints as lp
from direct import fw as transform
from models import basepoint
from sage.all import GF, QQ, ZZ, PolynomialRing, matrix, prime_range, prod, vector

from quotient import CHARTS, co, fac, row, shiftdata, six


def rd(path):
    return json.loads(Path(path).read_text())


norms = rd(six.parents[1] / "higher3457/norm.json")


def choices(x, m):
    return [a for i, a in enumerate(x) if (m >> i) & 1]


def parity(x):
    return (-1) ** int(x).bit_count()


sol = rd(six / "solution.json")["coeff"]


def pfind():
    for p in prime_range(100003, 150000):
        if all(GF(p)(k).is_square() for k in (lp.d, lp.e)):
            yield p


def run(p, l, m):
    K = GF(p * p, name="omega", modulus="primitive")
    kk = GF(p)
    x = PolynomialRing(K, "x").gen()
    W = list(map(K, lp.W))
    F = prod(x - w for w in W)
    r, s = [K(kk(k).sqrt()) for k in (lp.d, lp.e)]

    assert r and s and len(set(W)) == 5

    def cv(l, m):
        g = [r, s][l]
        return [(K(c[0]) + K(c[1 + l]) * g) * K(b) for c, b in zip(lp.alpha[l], row(m))]

    l1 = 1 if m == 32 else l
    a0 = cv(l, 32)
    a1 = cv(l1, m)
    a = [x / y for x, y in zip(a1, a0)]

    def sroot(A):
        v = [t.sqrt() for t in A[:4]]
        assert prod(v) ** 2 == A[4]
        return v + [prod(v)]

    z = sroot(a0)
    d = sroot(a)
    z1 = [x * y for x, y in zip(z, d)]

    def signed(A, u):
        return [c * parity((1 << j) & u) for j, c in enumerate(A[:4])] + [
            A[4] * parity(u)
        ]

    Y, b0 = basepoint()
    Y, b0 = list(map(K, Y)), list(map(K, b0))
    if m != 32:
        D, eta = shiftdata(m)
        D, eta = list(map(K, D)), list(map(K, eta))
        rho0 = rd("rho.json")[str(m)]
        rh = [[K(QQ(c)) for c in t] for bit, t in rho0 if not bit]
    else:

        def cv0(t):
            return sum(u * K(QQ(v)) for u, v in zip([1, r, s, r * s], t))

        oo = lp.B
        D = [-cv0(oo["u"][1]), cv0(oo["u"][0]), cv0(oo["v"][1]), cv0(oo["v"][0])]
        eta = list(map(cv0, oo["scale"]))
        rho0 = rd("rho-base.json")
        rh = [
            [sum(K(QQ(t)) * v for t, v in zip(c, [1, r, s, r * s])) for c in row0]
            for row0 in rho0
        ]
    assert len(rh) == 4
    rho = [
        transform([c * prod(choices(d[:4], u)) for u, c in enumerate(y)]) for y in rh
    ]
    bd = [x * y for x, y in zip(eta, d)]
    Y1, b1 = lp.trans(Y, b0, D, bd)

    def halves(YY, BB):
        """Interpolate all signed halves by a five by five linear system."""
        b, c, m, n = YY
        U = x * x - b * x + c
        V = m * x + n
        ret = []
        for u in range(16):
            bt = signed(BB, u)
            assert all(t * t == U(w) and t for t, w in zip(bt, W))
            M = matrix(K, [[1, w, w * w, -p, -p * w] for w, p in zip(W, bt)])
            q = M.solve_right(vector(K, [p * w * w - w**3 for w, p in zip(W, bt)]))
            a = x**2 + q[4] * x + q[3]
            g = x**3 + q[2] * x * x + q[1] * x + q[0]
            L = (g * V.inverse_mod(U)) % U
            assert not L[1] and L[0] and g * g - U * a * a == L[0] ** 2 * F
            h = -1 / L[0]
            t = [b - 2 * w + 2 * v for w, v in zip(W, bt)]
            aa = (prod(x - w + t0 for w, t0 in zip(W, bt)) * V.inverse_mod(U)) % U
            assert not aa[1] and aa[0] ** 2 == prod(t)
            ret.append((a, (h * g) % a, h, bt, t, aa[0]))
        return ret

    R = halves(Y, b0)
    S = halves(D, bd)
    M = halves(Y1, b1)
    addition = {}
    for e0, (u, v, *_) in enumerate(R):
        for t0, (uu, vv, *_) in enumerate(S):
            h = v + u * (((vv - v) * u.inverse_mod(uu)) % uu)
            h = h / h[3]
            u3, v3, *_ = M[e0 ^ t0]
            assert (h * h - u * uu * u3) % F == 0
            a = (v * h.inverse_mod(u)) % u
            assert not a[1] and a[0]
            assert h * h - a[0] ** (-2) * F == u * uu * u3 and (-h * a[0]) % u3 == v3
            addition[e0, t0] = [h(w) / (u(w) * uu(w)) for w in W]
    # Use identical auxiliary roots in both sets of eigenvectors.
    cache = {}

    def params(l, m, i):
        """Return B_j at the 16 signs, kappa(+), the radical tuple, and den/lambda."""
        t = [r, s][l]
        k = 4 * l + i
        c = co[str(m)]["coeff"][i] if m != 32 else sol[k]
        if m != 32:
            assert c == sol[k] * co[str(m)]["ratio"][i]
        lam = (ZZ(norms[k][1]) + ZZ(norms[k][2]) * t) * ZZ(norms[k][4]) * ZZ(c)
        den, dd, ff, sc = fn.fac[l, i]
        f = fac[str(m)][i]
        if i not in cache:
            cache[i] = [K(y).sqrt() for y in dd]
        dr = cache[i]
        X = [
            [(K(a) + K(b) * t) * K(QQ(v)) for (a, b), v in zip(sc, f["scales"])]
            for _ in range(16)
        ]
        rows = [(mask, K(a) + K(b) * t, K(c) + K(d) * t) for mask, a, b, c, d in ff]
        for mask, a, b, g, _ in f["factors"]:
            a, b = QQ(a), QQ(b)
            den *= math.lcm(int(a.denominator()), int(b.denominator()))
            rows.append((mask, K(a), K(b * (QQ(g) / prod(choices(dd, mask))).sqrt())))
        kap = K.one()
        for mask, A, B in rows:
            y1 = B * prod(choices(dr, mask))
            if not mask.bit_count() % 2:
                kap /= A + y1
            for o in range(16):
                for j in range(4):
                    if mask >> j & 1:
                        X[o][j] *= A + parity(mask & o) * y1
        return X, kap, dr, den / lam

    def proj(i, P, CC, Z, YY, theta=False):
        """Project the semilinear trace of 1 in the charts, and 1 for the quotient."""
        X, kap, dr, scale = P
        js = [j for j in range(5) if i != j]
        Delta = YY[0] ** 2 - 4 * YY[1]
        out = []
        for rr, (u, v, h, beta, t, aa) in enumerate(CC):
            ar = signed(Z, rr)
            mu = [ar[i] * ar[j] for j in js]
            H = t[i] * prod(beta[i] + beta[j] - W[i] + W[j] for j in js)
            assert H == u(W[i]) * h**2 * t[i] ** 4 and H
            iw = [K.one()]
            track = [rr]
            c = [K.one()]
            for mm in range(1, 16):
                j = (mm & -mm).bit_length() - 1
                q = mm ^ (1 << j)
                k0 = js[j]
                iw.append(iw[q] * X[q][j] / mu[j])
                _, _, _, be, tt, AA = CC[track[q]]
                cc = (
                    Delta * AA / (tt[i] ** 3 * tt[k0] * (be[i] + be[k0] - W[i] + W[k0]))
                )
                c.append(c[q] * dr[j] * cc)
                track.append(track[q] ^ (15 ^ (1 << k0) if k0 < 4 else 15))
            vs = sum(iw) if theta else sum(a * b for a, b in zip(iw, transform(c)))
            G = H * scale * kap / iw[15] * vs**2 / 16
            assert G
            if theta:
                assert G == rho[i][rr] ** 2
            elif rr:
                assert G == out[0][0]
            out.append((G, vs, h * t[i] ** 2))
        return out

    for i in range(4):
        P = params(l, 32, i)
        Q = params(l1, m, i)
        Pr = (
            [[a / b for a, b in zip(x, y)] for x, y in zip(Q[0], P[0])],
            Q[1] / P[1],
            Q[2],
            Q[3] / P[3],
        )
        A = proj(i, P, R, z, Y)
        B = proj(i, Q, M, z1, Y1)
        C = proj(i, Pr, S, d, D, True)
        ans = None
        for e0, (G, v, a) in enumerate(A):
            for t0, (_, w, b) in enumerate(C):
                G1, u, c = B[e0 ^ t0]
                ratio = 4 * rho[i][t0] * u / (v * w) * c / (a * b) * addition[e0, t0][i]
                assert ratio**2 == G1 / G
                if ans is None:
                    ans = ratio
                assert ans == ratio
        print(f"p={p} l={l} m={m} i={i}, 256 joint sign tests", flush=True)
    return 4 * 16 * 16


if __name__ == "__main__":
    p = next(pfind())
    assert p == 100103
    total = sum(run(p, l, m) for l, m in CHARTS + [(0, 32)])
    assert total == 8192
    print("All", total, "joint signs agree.")
