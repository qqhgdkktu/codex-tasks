"""Evaluate a coherent signed norm and recover a rational local square class."""

import itertools
import pickle

from cases import ORIENT
from localpts import W, half, lp, lut, params, r0
from sage.all import ZZ, prod
from second import (
    Cube,
    Sub,
    cert,
    ground,
    ll,
    mat,
    mon,
    mul,
    projection,
    rootlist,
    zero,
)

from normsign import par, sg
from common import baseval
from linear import groups
from prepoints import ref, valc


def cv(x):
    return Sub([a * sg(j & local_sig) for j, a in enumerate(x.v)], x.D)


def load(prefix, m, i, t):
    return pickle.load(open(f"{prefix}{m}-{i}-{t}.pkl", "rb"))


def globalroot(m, i, t, r, em, dr, e0):
    K = r.parent()

    def cvq(a):
        return K(ZZ(a.numerator)) / K(ZZ(a.denominator))

    def ev(q):
        return cvq(q[0]) + cvq(q[1]) * r

    def elt(z, basis):
        return sum(basis[j] * ev(v) for j, v in z.items())

    M = [e0 * v for v in em]
    for d in dr:
        M += [a * d for a in M]
    V, C, a, Z, D = load("w", m, i, t)
    H, s, q = load("t", m, i, t)
    J = [x * ZZ(y) for x, y in zip(M, D)]
    X = {u: elt(v, J) for u, v in V.items()}
    # h_tau=(tau y)/y, y^2 = signed product. H selects the coherent signs.
    invg = [(u, x.inv()) for u, x in X.items()]
    h = 0
    for g, (l, A) in Z.items():
        h += sg(g & H) * ev(A) * mul([x for u, x in invg if par(u & g)], e0) / J[l]
    y = (len(Z) * ev(q)) / h
    assert (y * y - (s * ev(a) * cvq(C)) * mul(X.values(), e0)).zero()
    rows, known, abc, eta = load("a", m, i, t)
    assert (y * y - s * mul([elt(v, M) for v in rows.values()], e0)).zero()
    return y * mul([elt(v, M) for v in known], e0), abc, s


def geometric(A, B):
    X, f = lp.trans(A, [1] * 4, B, [1] * 4)
    assert all(
        (u * v * v * lp.U(A, w) - lp.U(X, w)).zero()
        for v, w, u in zip(f, W, [lp.U(B, w) for w in W])
    )
    return X, f


def w4(a, roots, i, dr, js, one):
    z = W[a]
    V = [roots[a, j] for j in range(5) if j != a]
    e = [sum(mul(y, one) for y in itertools.combinations(V, u)) for u in range(1, 5)]
    s, b, h, c = e
    # u(x)=(x-z)^2-b(x-z)+c, v = s*(x-z)^2-h*(x-z) mod u
    Y = (2 * z + b, z * z + b * z + c, s * b - h, -s * c - z * (s * b - h))
    lp.check(Y)
    if i == a:
        # roots[a,j] chosen to be dr[j]
        assert all((roots[a, j] - d).zero() for j, d in zip(js, dr))
        return Y, one
    x = roots[a, i]
    v = x * x
    red = one
    for j in range(5):
        if j == a or j == i:
            continue
        X = roots[a, j] / x
        y = dr[js.index(j)] / dr[js.index(a)]
        assert (X * X + y * y - 1).zero()
        v *= (1 + X + y) / (1 + y)
        red *= (one + y) / 2
    assert (lp.U(Y, W[i]) - v * v * red).zero()
    return Y, v


def part(m, i, r, M, Y, z, als, ar, dr, one):
    js = [j for j in range(5) if j != i]
    dd = [W[i] - W[j] for j in js]

    def val(c):
        return c[0] + c[1] * r

    roots, ff = cert(m, i)
    sc = [sum(v * val(q) for v, q in zip(M, row)) for row in roots]
    ar = ar[:4] + [mul(ar[:4], one)]
    beta = [x * y for x, y in zip(ar, z)]
    assert all((b * b - lp.U(Y, w)).zero() for b, w in zip(beta, W))
    assert (mul(beta, one) - lp.nrm(Y)).zero()
    for a, u in zip(ar, als):
        assert (a * a - u).zero()
    Q, t2 = half(Y, beta)
    t, A = mat(None, beta, Y, one)
    drs = mon(dr, one)
    dds = mon(dd, ZZ.one())
    lines = []
    lams = [M[0]] * 16
    corr = M[0]
    for x, N, P, c0 in ff:
        a, g, h, k, o, q = map(val, c0)
        V = M[x] * g + a
        Y1 = (M[x] * k + h) * M[P]
        C = M[x] * q + o
        lines.append((N, one * V, drs[N] * Y1))
        lams[N] *= V * V - Y1 * Y1 * dds[N]
        corr *= C
    scales = [
        sc[j] / prod(lams[t] for t in range(1, 16) if t >> j & 1) for j in range(4)
    ]
    params0 = lut(lines, scales, one)
    ca = valc(m, i, r, M)
    G, sv, s1, iw, gc = projection(i, ar, dr, beta, Y, t, A, one, params0, corr / ca)
    G = ground(G)
    b2 = t2[i] * sv / 4
    arith = gc * 16 / (s1 * s1)
    assert (lp.U(Q, W[i]) * b2 * b2 * arith - G).zero()
    return Q, b2, arith, G


def ga(m, i, r, M, dr, one):
    l = groups[m]["l"]
    den, dd, ff, sc = params(l, m, i)
    drs = mon(dr, one)
    X, kap = lut(
        [(o, one * (a + b * r), drs[o] * (c + d * r)) for o, a, b, c, d in ff],
        [a + b * r for a, b in sc],
        one,
    )
    ar = [M[1 << j] for j in range(4)] + [M[15]]
    js = [j for j in range(5) if j != i]
    iw = [one]
    for u in range(1, 16):
        j = (u & -u).bit_length() - 1
        q = u ^ (1 << j)
        iw.append(iw[q] * X[j, q] / (ar[i] * ar[js[j]]))
    return (
        sum(iw)
        * r0[i]
        / 4
        * prod(x + r * y for x, y in sc)
        / mul([ar[i] * ar[j] for j in js], one)
    )


def go(p, m, b, i, t, high=1, modify=0):
    _, _, r, data = pickle.load(open(f"pt{p}-{m}-{b}-{high}.pkl", "rb"))
    _, mask, idx, D, M, Y, z, al = data
    global local_sig
    local_sig = sum(1 << j for j, k in enumerate(idx) if t >> k & 1)
    assert local_sig and (len(D) == 2 or p == 2 and len(D) == 4 and local_sig == 2)
    mm = list(map(cv, M))
    assert all(zero(x - y * sg(j & t)) for j, (x, y) in enumerate(zip(mm, M)))
    js = [j for j in range(5) if j != i]
    dd = [W[i] - W[j] for j in js]
    abc = [j for j in range(4) if (t ^ (15 if par(t) else 0)) >> j & 1]
    if len(abc) > 2:
        abc = [j for j in range(5) if j not in abc]
    extra = [(a, j) for a in abc for j in range(5) if j != a and a != i and j != i]
    rr, ds = rootlist(
        al[:4] + [M[0] * d for d in dd + [-1] + [W[a] - W[j] for a, j in extra]], p
    )
    one = Cube(ds, M[0])
    ar = rr[:4]
    dr = rr[4:8]
    I = rr[8]
    roots = dict(zip(extra, rr[9:]))
    for a in abc:
        if a == i:
            for j, d in zip(js, dr):
                roots[a, j] = d
        else:
            roots[a, i] = I * dr[js.index(a)]
    if modify:
        ar = [-v if modify >> j & 1 else v for j, v in enumerate(ar)]
        for o, key in enumerate(extra):
            if modify >> (o + 4) & 1:
                roots[key] = -roots[key]
    if len(abc) == 2:
        a1, a2 = abc
        roots[a2, a1] = I * roots[a1, a2]
    R, H, sign = globalroot(m, i, t, r, M, dr + ([I] if m == 34 else []), one)
    assert H == abc
    U = lp.U
    Q, B, A, G = part(m, i, r, M, Y, z, al, ar, dr, one)
    H1 = ga(m, i, r, M, dr, one)

    yy, zz, aal = [list(map(cv, x)) for x in (Y, z, al)]
    for change in (False, True):
        if change:
            a = next(j for j in abc if j != i)
            roots[a, i] = -roots[a, i]
        T, V = w4(abc[0], roots, i, dr, js, one)
        if len(abc) == 2:
            U1, V1 = w4(abc[1], roots, i, dr, js, one)
            T, ts = geometric(T, U1)
            V = V * V1 * ts[i]
        Q1, sc = geometric(Q, T)
        xt, bet = ll.tangent(Q1)
        assert all((a - b).zero() for a, b in zip(xt, yy))
        at = [a / b for a, b in zip(bet, zz)]
        Q2, B2, A2, G2 = part(m, i, r, mm, yy, zz, aal, at, dr, one)
        assert all((a - b).zero() for a, b in zip(Q2, Q1))
        assert zero(cv(G) - G2)
        N = R * V * H1 / ar[i]
        if (N * N - U(T, W[i]) * A * A2).zero():
            assert not (N * N + U(T, W[i]) * A * A2).zero()
            break
        assert (N * N + U(T, W[i]) * A * A2).zero(), "wrong multiplier"
    else:
        raise ValueError("no orientation")
    # In the nonsplit cases use one fixed orientation at every place.
    assert change == ORIENT[m, i, t], (m, i, t, p, change)
    h = N * U(Q, W[i]) * sc[i] * B * B2
    assert (h * h - G * G2).zero() and not (h * h + G * G2).zero()
    root = ground(h)
    assert all(zero(v) for j, v in enumerate(root.v) if j & local_sig)
    k = ref(m, i, r)
    if p == 2:
        from second import rsqrt

        out = []
        for s in (1, -1):
            a = (G + G2 + s * 2 * root) / k
            assert all(zero(v) for j, v in enumerate(a.v) if j & local_sig)
            u = rsqrt(a.v[:2], D[:2])
            v = rsqrt([-w for w in a.v[:2]], D[:2])
            assert (u is None) != (v is None)
            out.append(int(u is None))
            assert min(q.precision_relative() for q in a.v[:2] if q) > 32
        assert out[0] != out[1]

        return out
    ans = []
    for s in (1, -1):
        a = (G + G2 + s * 2 * root).v[0] / k
        ans.append(baseval(p, a))
        assert a.precision_relative() > 12
    assert ans[0] ^ ans[1] == baseval(p, D[1])
    assert baseval(p, D[1]) == 1
    from second import wt

    assert wt.oddclass((G / k).v, D) == ans[0] & 2
    return ans
