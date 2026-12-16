"""The places inert in both quadratic fields."""

from localpts import *
from second import g2, pointdata
import sys, traceback
from gmpy2 import legendre
from sage.all import Qp
import special


def bar(z):
    a = z.polynomial()
    return a[0] - z.parent().gen() * a[1]


def conj(pt):
    l, r, Y, z = pt
    return l, -r, tuple(map(bar, Y)), list(map(bar, z))


def cross(pt, s, test=True):
    l, r, Y, z = pt
    D, eta = lp.loadbridge(s, r, True) if l else lp.loadbridge(r, s)
    G, V = lp.trans(Y, z, D, eta)
    if test:
        lp.test(G, V, lp.alpha_at(1 - l, s))
    return 1 - l, s, G, V


def preliminary(p, F, l, r, s):
    K = r.parent()
    A = lp.alpha_at(l, r)
    C = lp.pt_at(l, r)
    if l:
        C = lp.ptadd(C, K(W[0]), K(0))
    assert all(x == bar(x) for x in C[:2]) and all(x == -bar(x) for x in C[2:])
    special.conjug = bar
    for eps in [-1, 1]:
        a, b, u, v = C
        Y = special.half((a, b, eps * u, eps * v))
        pt = (l, r, Y, [K.one()] * 5)
        mid = cross(pt, s, False)
        H, o = cross(mid, -r, False)[2:]
        if H == tuple(map(bar, Y)):
            break
    else:
        raise ValueError("sign")
    mu = []
    for w, z, q in zip(W, A, o):
        assert q * bar(q) == 1
        c = 1 + 1 / q if q != -1 else r
        u = special.toF(U(Y, w) / z / c**2)
        assert u.precision_relative() > 10
        mu.append(u)
    reps = goodreps(p, F)
    addpts = lp.basispts(F, p, mu, reps)
    pts = lp.shiftpts(p, F, addpts)
    gen = lp.points(p, F, 30)
    a, b = next(gen), next(gen)
    for x, y in [a, b] + pts + [a, b]:
        Y = lp.ptadd(Y, K(x), K(y))
    Z = lp.coords(Y, A)
    lp.test(Y, Z, A)
    return l, r, Y, Z


def defect(p, pt, s):
    mid = cross(pt, s)
    back = cross(mid, -pt[1])
    assert back == conj(pt)
    for x, y in zip(back[3], pt[3]):
        assert x.precision_relative() > 12 and x != -bar(y)
    L = [pt, mid, back]
    a, b, c = project_base(p, L)
    err = []
    for x, y in zip(a, c):
        q = y / bar(x)
        assert q.precision_relative() > 12 and (q == 1 or q == -1)
        err.append(int(q == -1))
    return err, a


def fix(p, F, pt, err):
    l, r, Y, Z = pt
    K = r.parent()
    d = next(x for x in range(2, 500) if legendre(x, p) < 0)
    rep = lp.basispts(F, p, [F(d**t) for t in err], goodreps(p, F))
    pts = lp.shiftpts(p, F, rep)
    g = lp.points(p, F, 100)
    a, b = next(g), next(g)
    R = lp.addpts([a, b] + pts + [a, b])
    D, eta = ll.tangent(R)
    H, V = lp.trans(Y, Z, tuple(map(K, D)), list(map(K, eta)))
    lp.test(H, V, lp.alpha_at(l, r))
    return l, r, H, V


def solveboth(p, l, ms, prec=85):
    F = Qp(p, prec)
    K, r = lp.dual(p, F, [lp.d, lp.e][l])
    s = K([lp.e, lp.d][l]).sqrt()
    assert bar(s) == -s
    pt = preliminary(p, F, l, r, s)
    err, a = defect(p, pt, s)
    if any(err):
        pt = fix(p, F, pt, err)
        err, a = defect(p, pt, s)
        assert not any(err)
    vals = chartpoints(p, pt, a, set(ms))
    res = {}
    for m in ms:
        z = pointdata(p, pt, m, vals[m])
        assert z[0] == 0 and z[2] == []
        y = [g2(m, i, p, r, z, alternate=prec > 100) for i in range(4)]
        assert all(t < 2 for t in y)
        res[str(m)] = [dict(branch=0, mask=z[1], basis=[], classes=y)]
    return res


def both(todo, output, prec=85):
    ll.install()
    rows = {}
    for p, m, b, j, h in todo:
        if p in OLD or p in set(rd(six / "midnorm.json")["P"]):
            continue
        if any(legendre(int(t), p) > 0 for t in [lp.d, lp.e]):
            continue
        l = next(q for q, r in CHARTS if r == m)
        rows.setdefault((p, l), []).append(m)
    out = {}
    for (p, l), ms in rows.items():
        try:
            rec = solveboth(p, l, ms, prec)
            out.setdefault(str(p), {}).update(rec)
            print("OK", p, l, ms, flush=True)
            Path(output).write_text(json.dumps(out))
        except Exception:
            print("FAIL", p, l, ms, flush=True)
            traceback.print_exc(limit=6)
    assert (
        len(out) == 27
        and sum(len(t) for t in out.values())
        == sum(len(v) for v in rows.values())
        == 51
    )


if __name__ == "__main__":
    both(rd(sys.argv[1]), sys.argv[2], int(sys.argv[3]))
