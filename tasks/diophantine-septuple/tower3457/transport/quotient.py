"""Exact marked-chart constants in the 16-dimensional radical basis."""

import json
import os
from pathlib import Path

from localpoints import W, d, e
from rational import row
from sage.all import QQ, ZZ, lcm, prod

from marks import CHARTS, shiftdata

task = Path(os.environ["T"])
six = task / "sixteen3457/data"
fac = json.loads((six / "factors.json").read_text())
co = json.loads((six / "aligned.json").read_text())


def select(A, m):
    return prod(a for j, a in enumerate(A) if m >> j & 1)


def minus(m):
    return (-1) ** int(m).bit_count()


def normfactors(i, m):
    js = [j for j in range(5) if i != j]
    D = [W[i] - W[j] for j in js]
    z = fac[str(m)][i]
    r = fac["32"][i]
    L = []
    den = QQ.one()
    for f, negative in [(z, False), (r, True)]:
        for mask, p, q, g, c in f["factors"]:
            p, q, g, c = map(QQ, (p, q, g, c))
            assert p * p - g * q * q == c
            den *= QQ(lcm(p.denominator(), q.denominator())) ** (-1 if negative else 1)
            # Invert the factor in the source chart; retain its original denominator.
            if negative:
                p, q = p / c, -q / c
            L.append([int(mask), p, q * (g / select(D, mask)).sqrt()])
    sc = [QQ(a) / QQ(b) for a, b in zip(z["scales"], r["scales"])]
    return D, L, sc, den


def z0(n):
    return [QQ.zero() for _ in range(n)]


def mono(x):
    return [x] + z0(15)


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def scale(a, c):
    return [x * c for x in a]


def product(a, b, D):
    """Mask multiplication, D[I] is the square of the I-th monomial."""
    out = z0(len(a))
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i ^ j] += x * y * D[i & j]
    return out


def root(a, D, leaf=None):
    # Return None or a square root in the tower.
    n = len(a)
    if not any(a):
        return z0(n)
    if n == 1 and leaf is not None:
        return leaf(a[0])
    if n == 1:
        return [a[0].sqrt()] if a[0].is_square() else None
    k = n // 2
    u = a[:k]
    v = a[k:]
    c = D[k]
    if not any(v):
        z = root(u, D, leaf)
        if z is not None:
            return z + z0(k)
        z = root(scale(u, 1 / c), D, leaf)
        return None if z is None else z0(k) + z
    Delta = add(product(u, u, D), scale(product(v, v, D), -c))
    h = root(Delta, D, leaf)
    if h is None:
        return
    for q in (1, -1):
        x = root(scale(add(u, scale(h, q)), QQ(1) / 2), D, leaf)
        if x is None or not any(x):
            continue
        y = scale(product(v, inverse(x, D), D), QQ(1) / 2)
        assert product(x + y, x + y, D) == a
        return x + y


def inverse(a, D):
    if len(a) == 1:
        return [1 / a[0]]
    k = len(a) // 2
    bar = a[:k] + scale(a[k:], -1)
    n = product(a, bar, D)
    assert not any(n[k:])
    return product(bar, inverse(n[:k], D) + z0(k), D)


def project(i, E, parameters):
    """Coefficients of q(P1,P1) for the quotient projector in mask order."""
    D, L, sc, den = parameters
    ds = [select(D, z) for z in range(16)]
    js = [j for j in range(5) if i != j]

    def mulL(T, mask, a, b):
        return [
            a * v + b * T[s ^ mask] * ds[(s ^ mask) & mask] for s, v in enumerate(T)
        ]

    kap = mono(1)
    for o, a, b in L:
        if o.bit_count() % 2 == 0:
            n = a * a - b * b * ds[o]
            kap = mulL(kap, o, a / n, -b / n)
    out = z0(16)
    for M in range(16):
        t = mono(1)
        mask = 0
        mu = QQ(1)
        for j, k in enumerate(js):
            if M >> j & 1:
                t = [a * sc[j] * minus(s & (1 << j)) for s, a in enumerate(t)]
                for o, x, y in L:
                    if (o >> j) & 1:
                        t = mulL(t, o, x, y)
                for h in (i, k):
                    g = 1 << h if h != 4 else 15
                    mu *= E[mask & g]
                    mask ^= g
        out[mask] = sum(kap[s] * t[s] * ds[s] for s in range(16)) / (mu * E[mask])
    return out, den


def compute(m, l):
    H, eta = shiftdata(m)
    k = [d, e][l]
    a = [QQ(r) / s for r, s in zip(row(m), row(32))]
    E = [select(a[:4], z) for z in range(16)]
    assert all(not x.is_square() and not (x / k).is_square() for x in E[1:])
    beta = []
    for j, c in enumerate(eta):
        v = mono(0)
        v[1 << j if j < 4 else 15] = c
        beta.append(v)
    out = []
    for i in range(4):
        C, den = project(i, E, normfactors(i, m))
        C = scale(C, den / ZZ(co[str(m)]["ratio"][i]))
        hi = add(mono(H[0] - 2 * W[i]), scale(beta[i], 2))
        for j, w in enumerate(W):
            if i != j:
                hi = product(hi, add(add(beta[i], beta[j]), mono(w - W[i])), E)
        target = product(C, hi, E)
        assert any(target)
        square = root(target, E)
        bit = 0
        assert square is not None and product(square, square, E) == target
        print(
            "ok", m, i, bit, max(int(t.numerator().nbits()) for t in square), flush=True
        )
        out.append([bit, list(map(str, square))])
    return out


if __name__ == "__main__":
    ans = {}
    for l, m in CHARTS:
        ans[str(m)] = compute(m, l)
    Path("rho.json").write_text(json.dumps(ans))
    assert all(len(q) == 4 for q in ans.values())
