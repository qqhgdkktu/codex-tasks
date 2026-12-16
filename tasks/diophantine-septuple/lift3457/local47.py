"""Odd residue degrees in the two stages of the marked radical extensions."""

from paths import ROOT
from plan import fld, baseval
import localpoints as lp
import local_lift as ll
from marks import shiftdata
from rational import row
from localpoints import W, nrm, U
from sage.all import ZZ, prod, Qp

der = [prod(w - z for z in W if z != w) for w in W]


def half(Y, F):
    b, c, u, v = map(F, Y)
    beta = [F(U(Y, w)).sqrt() for w in W[:4]]
    beta.append(F(nrm(Y)) / prod(beta))
    h = [a / d for a, d in zip(beta, der)]
    s = []
    for _ in range(7):
        s.append(sum(h))
        h = [z * w for z, w in zip(h, W)]
    det = s[1] * s[1] - s[0] * s[2]
    B = (s[1] * s[2] + s[0] * (1 - s[3])) / det
    C = (s[1] * (1 - s[3]) + s[2] * s[2]) / det
    a0, a1, a2 = [s[k + 2] - B * s[k + 1] + C * s[k] for k in range(2, 5)]
    g2 = a0 - ll.s1
    g1 = a1 - a0 * ll.s1 + ll.s2
    g0 = a2 - a1 * ll.s1 + a0 * ll.s2 - ll.s3
    hh = -u / (g1 + g2 * b + b * b - c)
    H = (B, C, hh * (g1 + g2 * B + B * B - C), hh * (g0 - g2 * C - B * C))
    P = ll.tangent(H)[0]
    assert all(x == F(y) for x, y in zip(P, Y))
    return H


def span(xs):
    a = {0}
    for x in xs:
        a |= {y ^ x for y in a}
    return a


def vec(q):
    return [baseval(47, x) for x in q]


def check():
    ps = (13, 383, 1777, 4051, 106207, 4919737, 47)
    masks = set()
    allowed = {}
    for p in ps:
        assert ZZ(p).is_prime(proof=True)
        M = {
            sum(int(row(1 << j)[i].valuation(p) % 2) << j for j in range(7))
            for i in range(4)
        } - {0}
        masks |= M
        print(p, "valuation masks", sorted(M))
        for l, k in enumerate([lp.d, lp.e]):
            K, roots = fld(l, p, 155)
            if len(roots) == 1:
                assert pow(int(k), (p - 1) // 2, p) == p - 1
                print("inert", l)
                continue
            for z in roots:
                assert z * z == K(k)
                key = (l, int(z.residue(1)))
                alpha = lp.alpha_at(l, z)
                good = []
                for m in range(32, 64):
                    v = [baseval(p, x * y) for x, y in zip(alpha[:4], row(m))]
                    if 1 in span(v):
                        continue
                    assert p == 47 and not any(v)
                    good.append(m)
                if good:
                    allowed[key] = good
                print("split", key, good)
        kernel = [
            m for m in range(128) if all((r & m).bit_count() % 2 == 0 for r in masks)
        ]
        if p == 4919737:
            assert kernel == [0, 112]
    assert kernel == [0] and allowed == {
        (1, 22): [53, 55, 57, 59],
        (1, 25): [36, 38, 40, 42],
    }
    print("combined masks", sorted(masks), "kernel", kernel)
    return allowed


def second(allowed, prec):
    ll.pts0 = lambda p: lp.oddpoint(p, prec)
    pick, pts = ll.shifted(47)
    found = {}
    for pt in pts:
        l, z, Y, V = pt
        if z.parent().degree() != 1:
            continue
        key = (l, int(z.residue(1)))
        if key not in allowed:
            continue
        assert all(ll.ev(pt, i, 47, True).is_square() for i in range(4))
        for m in allowed[key]:
            yy = lp.trans(Y, V, *shiftdata(m))[0]
            lp.check(yy)
            H = half(yy, z.parent())
            lp.check(H)
            gam = vec([U(H, w) for w in W[:4]])
            for twist in range(128):
                v = vec([z.parent()(x) for x in row(twist)[:4]])
                assert 1 in span([x ^ y for x, y in zip(gam, v)])
            found[key, m] = gam
            print("precision", prec, key, m, gam, "128/128")
    assert len(found) == 8


if __name__ == "__main__":
    allowed = check()
    ll.install()
    for prec in (154, 197):
        second(allowed, prec)
