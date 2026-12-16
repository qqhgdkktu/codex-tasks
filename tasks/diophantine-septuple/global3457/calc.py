"""Finite field comparison of 16 conjugates of corrected projectors at a split prime."""

from vertical import *
from gmpy2 import mpz, iroot, legendre, next_prime
import time, itertools
from normalized import correction
from math import lcm
import random


def par(a):
    return (-1) ** a.bit_count()


def mul(x, y):
    a, b = x
    c, d = y
    return (a * c + ns * b * d) % p, (a * d + b * c) % p


one = (1, 0)


def neg(x):
    return (-x[0] % p, -x[1] % p)


def inv(x):
    a, b = x
    z = rec(a * a - ns * b * b)
    return (a * z % p, -b * z % p)


def sc(x, r):
    return (x[0] * r % p, x[1] * r % p)


def power(x, n):
    z = one
    while n:
        if n & 1:
            z = mul(x, z)
        x = mul(x, x)
        n >>= 1
    return z


def tot(xs):
    z = one
    for x in xs:
        z = mul(x, z)
    return z


def rec(c):
    if c % p == 0:
        raise ZeroDivisionError
    return pow(c, -1, p)


def add(a, b):
    return ((a[0] + b[0]) % p, (a[1] + b[1]) % p)


def char(x):
    if x % p == 0:
        raise ZeroDivisionError
    return int(legendre(x, p) < 0)


def rt(x):
    x %= p
    if char(x):
        return (0, rt(x * rec(ns))[0])
    a = (p - 1) >> two
    b = pow(x, (a + 1) // 2, p)
    t = pow(x, a, p)
    c = pow(ns, a, p)
    s = two
    while t != 1:
        u = t
        j = 0
        while u != 1:
            u = u * u % p
            j += 1
        d = pow(c, 1 << (s - j - 1), p)
        c = d * d % p
        s = j
        b = b * d % p
        t = t * c % p
    assert b * b % p == x
    return (b, 0)


def mono(X, f=mul, z=one):
    r = [z]
    for x in X:
        r.extend([f(t, x) for t in r])
    return r


def mmod(x, y):
    return x * y % p


def fw(v):
    v = v.copy()
    for b in [1, 2, 4, 8]:
        for s in range(16):
            if s & b:
                continue
            x, y = v[s], v[s ^ b]
            v[s], v[s ^ b] = x + y, x - y
    return [a % p for a in v]


def sfw(v):
    return list(zip(fw([z[0] for z in v]), fw([z[1] for z in v])))


def val(x):
    return int(x.numerator % p) * rec(int(x.denominator % p)) % p


def im(y):
    return (val(y[0]) + r * val(y[1])) % p


def lab(x, i):
    ids = jj[i]
    return sum((1 << j) for j, d in enumerate(ids) if ((x >> i) ^ (x >> d)) & 1)


def bits(x):
    return [z for z in range(4) if x >> z & 1]


jj = [[z for z in range(5) if z != i] for i in range(4)]
samples = read("tower3457/detection/samples.json")
f1 = read("sixteen3457/data/factors.json")


@lru_cache(None)
def prep(m, i):
    with ZipFile(here / f"{m}-{i}.zip") as ar:
        q = json.loads(ar.read("projector.json"))["roots"]
    l = int(m not in charts[:3])
    a = read(f"mixed3457/certificates/new{l}{i}.json")
    b = f1[str(m)][i]
    sub = [W[i] - W[j] for j in jj[i]]
    ff = []
    for h, x, y, d in a["factors"] + [
        [h, [x, 0], [y, 0], d] for h, x, y, d, _ in b["factors"]
    ]:
        t = mpq(d) / prod(sub[z] for z in bits(h))
        s = mpq(isqrt(t.numerator), isqrt(t.denominator))
        assert s * s == t
        ff.append((h, pair(x), [u * s for u in pair(y)]))
    cc = [[z * mpq(a1) for z in pair(v)] for v, a1 in zip(a["scale"], b["scales"])]
    return [list(map(pair, x)) for x in q], ff, cc


def init(m, p0, r0):
    global p, r, two, ns, w, e1, e2, e3, ds, art, mon, gamma
    p, r = p0, r0
    two = ((p - 1) & (1 - p)).bit_length() - 1
    ns = next(x for x in range(2, p) if char(x))
    w = [v % p for v in W]
    e1, e2, e3 = [sum(map(prod, itertools.combinations(w, k))) % p for k in [1, 2, 3]]
    ds = [mono([rt(w[i] - w[j]) for j in jj[i]]) for i in range(4)]
    k, al, g, _ = model(m)
    assert r * r % p == k % p
    art = [rt(im(a))[0] for a in al]
    assert all(art)
    mon = mono(art, mmod, 1)
    art.append(mon[-1])
    gamma = [fw([im(v) * t for v, t in zip(col, mon)]) for col in g]
    gamma.append([prod(x) % p for x in zip(*gamma)])
    if any(0 in t for t in gamma):
        raise ZeroDivisionError


def U(R, y):
    return (y * y - R[0] * y + R[1]) % p


def norm(R):
    b, c, u, v = R
    return ((u * c + v * b) * u + v * v) % p


def ptadd(P, x):
    b, c, u, v = P
    k = (-u * x - v) * rec(U(P, x)) % p
    a = u - b * k
    z = v + c * k
    bb = (e1 + k * k - b - x) % p
    cc = (e2 - 2 * k * a - c - b * x - (b + x) * bb) % p
    return (bb, cc, (-a - k * bb) % p, (k * cc - z) % p)


def tangent(R):
    b, c, u, v = R
    u1 = b - e1
    v1 = e2 + b * u1 - c
    x = (b * b - c + b * u1 + v1) % p
    y = (-e3 - u * u + b * v1 - c * u1 - c * (b + u1)) % p
    n = rec(2 * norm(R))
    h = (v * x - u * y) * n % p
    a = ((y * (u * b + v) + x * u * c) * n - b * h) % p
    t = (u + c * h - b * (a + b * h)) % p
    z = (v + c * (a + b * h)) % p
    bb = (-(2 * h * a - 1) * rec(h * h) - 2 * b) % p
    cc = ((a * a + 2 * h * t + e1) * rec(h * h) - 2 * c - b * b - 2 * b * bb) % p
    Y = (bb, cc, -(h * (bb * bb - cc) + a * bb + t) % p, (-z + (h * bb + a) * cc) % p)
    B = [(((h * j + a) * j + t) * j + z) * rec(h * U(R, j)) % p for j in w]
    assert all(q * q % p == U(Y, j) for q, j in zip(B, w)) and prod(B) % p == norm(Y)
    return Y, B, h


def firstpoint(seed=0):
    g = sum(char(gamma[i][0]) << i for i in range(4))
    found = {}
    for x in range(seed, seed + 500):
        vals = [(x - j) % p for j in w]
        if not prod(vals) or char(prod(vals)):
            continue
        t = sum(char(a) << j for j, a in enumerate(vals[:4]))
        y = rt(prod(vals))[0]
        if t ^ g in found:
            z, y0 = found[t ^ g]
            u = (y - y0) * rec(x - z) % p
            return ((x + z) % p, x * z % p, u, (y - u * x) % p)
        found[t] = x, y
    raise ValueError("bad points")


def geom(Y, B, i, M):
    # H and C_M. B over Fp2
    b, c, u, v = Y
    delta = (b * b - 4 * c) % p
    tt = [add(sc(q, 2), ((b - 2 * x) % p, 0)) for q, x in zip(B, w)]

    def ell(k):
        return add(add(B[i], B[k]), ((w[k] - w[i]) % p, 0))

    H = mul(tt[i], tot(ell(k) for k in jj[i]))
    if not M:
        return H, one
    h = neg(sc(one, u * rec(norm(Y))))
    z = sc(one, (b * u + v) * rec(norm(Y)))
    for k, q in zip(w, B):
        h, z = (
            add(mul(h, add(q, ((b - k) % p, 0))), z),
            add(mul(z, add(q, (-k % p, 0))), sc(h, -c)),
        )
    assert h == (0, 0) and mul(z, z) == tot(tt)
    v0 = ds[i][M]
    for j in bits(M):
        k = jj[i][j]
        v0 = mul(v0, mul(sc(z, delta), inv(tot([power(tt[i], 3), tt[k], ell(k)]))))
        z = sc(mul(tt[k], inv(z)), delta * delta)
        B = [v if j == k else neg(v) for j, v in enumerate(B)]
        tt = [add(sc(q, 2), ((b - 2 * x) % p, 0)) for q, x in zip(B, w)]
    return H, v0


def firstiw(m, i):
    _, ff, cc = prep(m, i)
    c = [im(t) * rec(art[i] * art[j]) % p for t, j in zip(cc, jj[i])]
    X = [[one for j in range(4)] for _ in range(16)]
    for n, a, b in ff:
        A, B = im(a), sc(ds[i][n], im(b))
        low, high = add((A, 0), B), add((A, 0), neg(B))
        for j in bits(n):
            for mask in range(1 << j):
                X[mask][j] = mul(X[mask][j], low if par(mask & n) == 1 else high)
    out = [one]
    for j in range(4):
        out.extend([sc(mul(x, X[v][j]), c[j]) for v, x in enumerate(out)])
    return sfw(out)


def allpts(m, seed=0):
    R = [firstpoint(seed)]
    for j in range(4):
        R.extend([ptadd(ptadd(t, w[j]), w[4]) for t in R])
    A = [tangent(t) for t in R]
    Y, B, h = A[0]
    B0 = [(x, 0) for x in B]
    Z = [[] for v in range(16)]
    for i in range(4):
        sums = firstiw(m, i)
        x = rt(U(R[0], w[i]))
        for s, (y, q, l) in enumerate(A):
            assert y == Y and all(
                (c * par(s & a)) % p == d for c, d, a in zip(B, q, [1, 2, 4, 8, 15])
            )
            mask = lab(s | ((s.bit_count() % 2) << 4), i)
            H, C = geom(Y, B0, i, mask)
            d = h * (Y[0] - 2 * w[i] + 2 * B[i]) ** 2 % p
            e = l * (Y[0] - 2 * w[i] + 2 * q[i]) ** 2 % p
            assert H == (U(R[0], w[i]) * d * d % p, 0)
            ratio = tot([C, sums[mask], inv(sums[0])])
            k = gamma[i][s]
            ratio = sc(ratio, d * gamma[i][0] * rec(e * k))
            assert not ratio[1]
            a = rt(k)
            n = tot([x, inv(rt(gamma[i][0])), a, ratio])
            assert mul(n, n) == (U(R[s], w[i]), 0), (s, i)
            Z[s].append(n)
    for s in range(16):
        Z[s].append(sc(inv(tot(Z[s])), norm(R[s])))
    return R, Z


def second(m, i, R, Z):
    rows = prep(m, i)[0]
    scales = [fw([im(v) * t for v, t in zip(col, mon)]) for col in rows]
    cor = correction(m, i)
    # Reduced pairs X ± Y R selected by sign of radical and mask
    FF = []
    T = sum((1 << j) for j in range(4) if ds[i][1 << j][1])
    for (M, N, P, co), (mc, muc) in zip(factors(m, i), cor):
        assert M == mc
        a, b, c, d = map(im, co)
        u, v = map(im, muc)
        ar = []
        for t in (mon[M], -mon[M]):
            x = (a + b * t) % p
            y = sc(ds[i][N], (c + d * t) * mon[P])
            plus = add((x, 0), y)
            minus = add((x, 0), neg(y))
            lm = mul(plus, minus)
            if not lm[0]:
                raise ZeroDivisionError
            assert not lm[1]
            ar.append((plus, minus, lm[0], (u + t * v) % p))
        FF.append((M, P, N.bit_count(), (N & T).bit_count(), ar))
    res = 0
    for s in range(16):
        mu = [rt(gamma[j][s]) for j in range(4)]
        mu.append(tot(mu))
        wts = [mul(mu[i], mu[j]) for j in jj[i]]
        B = sum(1 << j for j, z in enumerate(wts) if z[1])
        H, C = geom(R[s], Z[s], i, B)
        if H == (0, 0):
            raise ZeroDivisionError

        def pre(mask):
            return sc(
                inv(tot(wts[j] for j in bits(mask))),
                prod(scales[j][s] for j in bits(mask)),
            )

        # G=H*kappa/iw(15)*correction
        A = mul(H, inv(pre(15)))
        num = 1
        den = 1
        L = pre(T)
        F = one
        for M, P, n, t, ar in FF:
            x, y, l, cf = ar[(M & s).bit_count() % 2]
            b = x if par(s & P) == 1 else y
            # (1/iw(15))*kappa gives l^ceil(n/2)/b
            num = num * cf * l ** ((n + 1) // 2) % p
            F = mul(F, b)
            if t:
                den = den * l ** ((t + 1) // 2) % p
                if t % 2:
                    L = mul(L, b)
        A = sc(mul(A, inv(F)), num)
        if A == (0, 0):
            raise ZeroDivisionError
        test = sc(mul(C, L), par(T & B) * rec(den))
        ans = mul(power(A, (p - 1) // 2), inv(test))
        assert ans in (one, neg(one)), (p, r, m, i, s, ans)
        res |= int(ans != one) << s
    return res


def transform(x):
    for j in [1, 2, 4, 8]:
        x ^= (x << j) & sum(1 << v for v in range(16) if v & j)
    return x


def test(m, t, seed=0):
    init(m, *t)
    R, Z = allpts(m, seed)
    return [p, r, art[:4], [second(m, i, R, Z) for i in range(4)]]


def verify(folder):
    start = time.monotonic()
    N = 0
    for m in charts:
        rows = json.loads((folder / f"chi-{m}.json").read_text())
        assert len(rows) == (314 if m in charts[:3] else 323)
        for v in rows:
            assert v == test(m, v[:2])
            assert all(not transform(x) & 0xE880 for x in v[3])
        N += len(rows)
        print(
            "checked split characters",
            m,
            len(rows),
            round(time.monotonic() - start, 1),
            flush=True,
        )
    assert N == 2234
    print(N, "samples,", N * 16, "embeddings,", 64 * N, "signs")


if __name__ == "__main__":
    verify(Path(__file__).resolve().parent / "data")
