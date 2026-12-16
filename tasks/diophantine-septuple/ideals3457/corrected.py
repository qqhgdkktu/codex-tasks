"""Verify corrected octic classes at every place, using the quartic certificates."""

import json
import math
import sys
from collections import Counter

import verify as v
from gmpy2 import legendre
from octic import HERE, rows
from sage.all import QQ, ZZ, Qp, QuadraticField

import obstruction as ob

if not __debug__:
    raise SystemExit("Enable assertions.")
stats = Counter()


def good(i, h, p, r, roots):
    # Work in the residue field F_p[s]/(s^2-b), with a_1 a square, b=a_h nonsquare.
    assert p not in v.S and ZZ(p).is_prime(proof=True)
    a, g, tw = v.models[i]
    assert 0 < r < p and (r * r - v.D[v.A[i][0]]) % p == 0
    vals = [int((u + t * r) % p) for u, t in a]
    b = vals[h]
    assert len(roots) == 4 and legendre(b, p) == -1 and legendre(vals[1], p) == 1

    def times(x, y):
        return ((x[0] * y[0] + b * x[1] * y[1]) % p, (x[1] * y[0] + x[0] * y[1]) % p)

    terms = [(1, 0)]
    for j, (x, e) in enumerate(roots):
        assert e in (0, 1) and 0 < x < p
        z = (0, x) if e else (x, 0)
        assert times(z, z) == (vals[j], 0)
        terms.extend([times(w, z) for w in terms])
    for eps in (1, -1):
        for col, t in zip(g, tw):
            c = [
                int(
                    (
                        (col[2 * j] + r * col[2 * j + 1])
                        * (eps if j & 2 else 1)
                        * (t if v.A[i][2] else 1)
                    )
                    % p
                )
                for j in range(16)
            ]
            x, y = [sum(u[j] * a0 for a0, u in zip(c, terms)) % p for j in (0, 1)]
            assert legendre((x * x - b * y * y) % p, p) == 1
    stats["auxiliary K-places with residue degree two in the octic"] += 1


def reliable(x, p):
    return bool(x) and x.precision_relative() > 14 if p else not x.contains_zero()


def is_square(x, y, a, p):
    # Square test in k[t]/(t^2-a), valid also for the split algebra.
    n = x * x - a * y * y
    if not v.sq(n, p):
        return False
    q = n.sqrt()
    z = 2 * (x + q)
    if not reliable(z, p):
        z = 2 * (x - q)
    return v.sq(z, p) or v.sq(a * z, p)


def square4(p, a, b, u, w, y, z):
    # W=u+w*sqrt(a)+(y+z*sqrt(a))*sqrt(b).
    if v.sq(a, p):
        c = a.sqrt()
        return all(is_square(u + t * w, y + t * z, b, p) for t in (c, -c))
    x = u * u + a * w * w - b * (y * y + a * z * z)
    q = 2 * (u * w - b * y * z)
    n = x * x - a * q * q
    if not v.sq(n, p):
        return False
    for t in (n.sqrt(), -n.sqrt()):
        d = (x + t) / 2
        if not reliable(d, p) or not v.sq(d, p):
            continue
        for e in (d.sqrt(), -d.sqrt()):
            f = q / (2 * e)
            l, m = 2 * (u + e), 2 * (w + f)
            if not reliable(l * l - a * m * m, p):
                continue
            return is_square(l, m, a, p) or is_square(b * l, b * m, a, p)
    return False


def linear(bits, vv):
    span = {0}
    for b in bits:
        span |= {x ^ b for x in span}
    return vv in span


@v.lru_cache(None)
def selected(i, p, e):
    l, m, k = v.A[i]
    r = v.loc(l, p)[e]
    assert len(v.loc(l, p)) == 2
    P = r.parent()
    a = [int(u) + int(t) * r for u, t in v.models[i][0]]
    H, f = v.common(a, p)
    L = P
    if H:
        X = v.PolynomialRing(P, "X").gen()
        d = P(f.unit_part().residue().lift()) * p ** (H - 1)
        L = P.extension(X**2 - d, names="s")
        roots = [L(u.sqrt()) if v.sq(u, p) else L.gen() * L((u / d).sqrt()) for u in a]
    else:
        roots = [u.sqrt() for u in a]
    good = []
    for line in (v.U / "completions.log").read_text().splitlines()[:-1]:
        q, _, l0, m0, k0, e0, mask, h, b = map(int, line.split())
        if q == 0:
            e0 = int(e0 < 0)
        if (p, l, m, k, e) != (q, l0, m0, k0, e0):
            continue
        vals = [(-x if mask >> j & 1 else x) for j, x in enumerate(roots)]
        B, g = v.common(v.embed_g(i, L(r), vals), p)
        assert h == H and b == B
        good.append((mask, b, g))
    assert good, (i, p, e)
    return L, roots, good, H, f


def supported(i, h, p, e, a, b, u, w, y, z):
    if square4(p, a, b, u, w, y, z):
        stats["K-places with square image on the support or at infinity"] += 1
        return
    L, roots, avail, H, f = selected(i, p, e)
    aa = not v.sq(a, p)
    bb = not v.sq(b, p)
    for s in range(4):
        # If either root is nonsplit, identify masks differing by conjugation.
        if (aa or bb) and s > (s ^ (int(aa) + 2 * int(bb))):
            continue
        if not aa and not bb:
            x = a.sqrt() * (-1 if s & 1 else 1)
            c = b.sqrt() * (-1 if s & 2 else 1)
            y0 = v.sym(u + x * w + c * (y + x * z), p)
            if not y0:
                continue
            bits = []
            for mask, B, g in avail:
                if ((mask >> 1 & 1) + 2 * (mask >> h & 1)) != s:
                    continue
                if p in (0, 2):
                    assert H == B == 0
                    bits.extend(range(8 if p else 2))
                elif not H and not B:
                    bits.extend((1, 2))
                elif 1 not in (H, B):
                    bits.append(v.sym(-f if H else -g, p))
                elif 2 not in (H, B):
                    bits.append(1)
                else:
                    raise AssertionError
            assert linear(bits, y0), (i, h, p, e, s, y0, bits)
            stats["nonzero split octic classes on the support or at infinity"] += 1
        else:
            assert H and p not in (0, 2)
            x = roots[1] * (-1 if s & 1 else 1)
            c = roots[h] * (-1 if s & 2 else 1)
            cl = v.sym(L(u) + x * L(w) + c * (L(y) + x * L(z)), p)
            if not cl:
                continue
            alt = s ^ (int(aa) + 2 * int(bb))
            # Classes are compared in the orientation of each completion.
            for mask, B, g in avail:
                t = (mask >> 1 & 1) + 2 * (mask >> h & 1)
                if t not in (s, alt):
                    continue
                if not B:
                    break
                X = roots[1] * (-1 if t & 1 else 1)
                Y = roots[h] * (-1 if t & 2 else 1)
                d = v.sym(L(u) + X * L(w) + Y * (L(y) + X * L(z)), p)
                c0 = v.sym(g, p)
                q = int(L.residue_field().order())
                if (
                    (d // 2) * (c0 % 2)
                    + (d % 2) * (c0 // 2)
                    + (d // 2) * (c0 // 2) * ((q - 1) // 2)
                ) % 2 == 0:
                    break
            else:
                raise AssertionError((i, h, p, e, s, cl))
            stats["nonzero nonsplit octic classes on the support"] += 1


def outside(J, l, ps):
    u, w = J.basis()
    m = QQ(w[1])
    assert not u[1] and u[0] > 0 and m > 0
    n = ZZ(u[0] / m)
    for p in v.df[l]:
        assert J.norm().valuation(p) % 4 == 0
    P = ZZ(math.prod(v.S + v.df[l] + ps))
    for k in (m.numerator(), m.denominator(), n):
        y = abs(k).prime_to_m_part(P)
        assert y.is_square() and y.sqrt().is_square()


def compute(i, j, h, data):
    r = rows[4 * i + j]
    l = v.A[i][0]
    d = v.D[l]
    K = QuadraticField(ZZ(d), "r")

    def key(c):
        return QQ(c[0]) + K.gen() * QQ(c[1])

    a, b = [key(v.models[i][0][s]) for s in (1, h)]
    H, Y = map(key, data[0])
    assert H and Y
    u, w, y, z = map(key, ob.octics[4 * i + j][str(h)])
    U, W, C, D = H * u + a * Y * w, H * w + Y * u, H * y + a * Y * z, H * z + Y * y
    X1, Y1 = map(key, r["sol"][1])
    T = key(r["scale"])
    X = T * X1
    Z = T * Y1
    assert (
        U**2 + a * W**2 - b * (C**2 + a * D**2)
        == X * (H**2 + a * Y**2) + 2 * a * H * Y * Z
    )
    assert 2 * (U * W - b * C * D) == Z * (H**2 + a * Y**2) + 2 * H * Y * X
    for p in [0] + v.S:
        for e, t in enumerate(v.loc(l, p)):
            supported(i, h, p, e, *(g[0] + g[1] * t for g in (a, b, U, W, C, D)))
            stats["support and real K-places"] += 1
    E = U**2 + b * C**2 - a * (W**2 + b * D**2)
    F = 2 * (U * C - a * W * D)
    J = K.ideal(U**2, a * W**2, b * C**2, a * b * D**2)
    L = K.ideal(E**2, b * F**2)
    sp = set()
    for p, t, roots in data[1]:
        assert (p, t) not in sp and p not in r["aux"]
        good(i, h, p, t, roots)
        sp.add((p, t))
    ps = sorted(set(r["aux"]) | {p for p, t in sp})
    outside(J, l, ps)
    outside(L, l, ps)
    for p in ps:
        assert d % p and legendre(d, p) == 1
        e = Qp(p, 105 + v.extra)(d).sqrt()
        for root in (e, -e):
            t = int(root.residue())
            if (p, t) in sp:
                continue
            br = (
                next((x for x in ob.conditions[i] if x[:2] == (p, t)), None)
                if p in r["aux"]
                else None
            )
            if br is None:

                def order2(g, root=root, p=p):
                    f = g[0] + g[1] * root
                    assert reliable(f, p)
                    return int(f.valuation())

                aa, bb, u0, w0, c0, d0, e0, f0 = map(order2, (a, b, U, W, C, D, E, F))
                assert aa % 2 == bb % 2 == 0
                assert min(2 * u0, 2 * w0 + aa, 2 * c0 + bb, 2 * d0 + aa + bb) % 4 == 0
                assert min(2 * e0, 2 * f0 + bb) % 4 == 0
                stats["conjugate K-places with even orders"] += 1
                continue

            def eval0(g, root=root):
                return g[0] + g[1] * root

            vals = [eval0(g) for g in (U, W, C, D)]
            roots = []
            for g, k in ((a, 1), (b, h)):
                m = eval0(g).sqrt()
                roots.append(m if int(m.residue()) == br[k + 2] else -m)
            allowed = {(s >> 1 & 1) + 2 * (s >> h & 1) for s in ob.test(i, br, True)}
            for s in range(4):
                x, y = [(-1 if s >> k & 1 else 1) * z for k, z in enumerate(roots)]
                f = vals[0] + vals[1] * x + y * (vals[2] + x * vals[3])
                assert reliable(f, p)
                if f.valuation() % 2:
                    assert s in allowed, (i, j, h, p, t, s)
                    stats["odd split octic places"] += 1
    stats["corrected octics"] += 1


def main():
    data = json.loads((HERE / "corrected.json").read_text())
    required = {f"{i}-{j}-{h}" for i in range(13) for j in range(4) for h in (0, 2, 3)}
    assert set(data) == required
    for line in data:
        i, j, h = map(int, line.split("-"))
        compute(i, j, h, data[line])
        print("passed", line, flush=True)
    for key in sorted(stats):
        print(key, stats[key])


if __name__ == "__main__":
    v.extra = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    main()
