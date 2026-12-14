"""Recompute all outside signs with arithmetic in Z, F_p and F_{p²}, no p-adic objects."""

import itertools
import json
import sys
from math import gcd, isqrt, lcm, prod
from pathlib import Path

from sage.all import QQ, ZZ, Mod


def read(fn):
    return json.load(open(fn))


T = str(Path(__file__).resolve().parents[1])
curve = read(T + "/unbounded/genus2/certificates/fast_cert.json")
W = curve["curve"]["quintic_roots"]
J = read(T + "/rank3457/quadratic/aligned.json")
small = set(curve["selmer"]["support"] + [317, 353, 433, 887])


def strip(n, P):
    n = abs(n)
    assert n
    for p in P:
        while n % p == 0:
            n //= p
    return n


for a, b in itertools.combinations(W, 2):
    assert strip(a - b, small) == 1


def v(n, p):
    if not n:
        return 10000
    t = 0
    while n % p == 0:
        t += 1
        n //= p
    return t


def root(x, p):
    return int(Mod(int(x), int(p)).sqrt())


def status(x, p):
    return 0 if x % p == 0 else (1 if pow(x, (p - 1) // 2, p) == 1 else -1)


allp = set()
vertical = read(sys.argv[1])["vertical"]
for j, (l, i) in enumerate(itertools.product(range(2), range(4))):
    k = J["de"[l]]
    inp = read(f"certificates/new{l}{i}.json")
    P = set(read(f"certificates/sup{l}{i}.json"))
    allp.update(P)
    assert P >= small and strip(k, P) == 1
    assert all(v(k, p) <= 1 for p in P)
    D = [W[i] - w for w in W if w != W[i]]
    a, b, s, g = J["witnesses"][i][4 + l]
    assert gcd(a, b) == 1
    un = a * a - k * b * b
    assert isqrt(strip(un, small)) ** 2 == strip(un, small)
    fac = []
    for m, x, y, d0 in inp["factors"]:
        A = list(map(QQ, x + y))
        h = lcm(*[int(c.denominator()) for c in A])
        a0, a1, b0, b1 = [int(c * h) for c in A]
        g0 = int(d0)
        assert strip(g0, small) == 1
        t0 = a0 * a0 + k * a1 * a1 - g0 * (b0 * b0 + k * b1 * b1)
        t1 = 2 * (a0 * a1 - g0 * b0 * b1)
        n = t0 * t0 - k * t1 * t1
        ms = [q for q in range(4) if m >> q & 1]
        scale = (QQ(g0) / prod(D[j] for j in ms)).sqrt()
        if a1 != 0:
            assert strip(n * h, P) == 1
        else:
            assert (
                not t1
                and not b0 * b1
                and t0 % (h * h) == 0
                and strip(t0 // (h * h), P) == 1
            )
            assert gcd(a0, b0, b1, h) == 1
        fac.append(
            (
                ms,
                h,
                a0,
                a1,
                b0,
                b1,
                t0,
                t1,
                n,
                int(scale.numerator()),
                int(scale.denominator()),
            )
        )
    odd = []
    nbdy = 0
    new = {}
    for p in sorted(P - small):
        if not any(n % p == 0 or h % p == 0 for ms, h, *q, n, g, h0 in fac):
            continue
        typ = status(k, p)
        r = root(k, p) if typ == 1 else 0
        eta = k if typ == -1 else next(j for j in range(2, 500) if status(j, p) == -1)

        def mul(x, y, p=p, eta=eta):
            return (
                (x[0] * y[0] + eta * x[1] * y[1]) % p,
                (x[1] * y[0] + x[0] * y[1]) % p,
            )

        def plus(x, y, p=p):
            return tuple((a + b) % p for a, b in zip(x, y))

        arcs = [
            (root(dd, p), 0)
            if status(dd, p) == 1
            else (0, root(dd * pow(eta, -1, p), p))
            for dd in D
        ]
        signs = []
        vs = []
        for rootp in [r, -r] if typ == 1 else [0]:

            def residue(A, B, k=k, p=p, typ=typ, rootp=rootp):
                if typ == 1:
                    if (A + B * rootp) % p:
                        return 0, ((A + B * rootp) % p, 0)
                    mod = p
                    rr = rootp
                    if A == B == 0:
                        return 10000, (0, 0)
                    n = 0
                    while (A + B * rr) % mod == 0:
                        n += 1
                        rr = (
                            rr - ((rr * rr - k) // mod) * pow(2 * rr, -1, p) * mod
                        ) % (mod * p)
                        mod *= p
                    return n, (((A + B * rr) // (mod // p)) % p, 0)
                if typ == -1:
                    x = min(v(A, p), v(B, p))
                    if x >= 10000:
                        return 10000, (0, 0)
                    return x, ((A // (p**x)) % p, (B // (p**x)) % p)
                assert k % p == 0 and v(k, p) == 1
                x = min(2 * v(A, p), 1 + 2 * v(B, p))
                if x >= 10000:
                    return 10000, (0, 0)
                val = (B if x % 2 else A) // p ** (x // 2) * pow(k // p, -(x // 2), p)
                return x, (val % p, 0)

            va, ua = residue(a, b)
            assert va % 2 == 0
            ch = (
                status(ua[0] ** 2 - eta * ua[1] ** 2, p)
                if typ == -1
                else status(ua[0], p)
            )
            assert ch != 0
            units = [0] * 4
            half = 0
            ordL = 0
            for ms, h, a0, a1, b0, b1, t0, t1, n, sx, sy in fac:
                if n % p and h % p:
                    continue
                y, _ = residue(t0, t1)
                for z in ms:
                    units[z] += y
                if len(ms) % 2:
                    half += y - 2 * v(h, p) * (2 if not typ else 1)
                if not y:
                    continue
                X, u0 = residue(a0, a1)
                Y, u1 = residue(b0, b1)
                m = min(X, Y)
                assert 2 * m <= y
                ordL += m
                if 2 * m == y:
                    continue
                assert X == Y and sx % p and sy % p
                val = (sx * pow(sy, -1, p) % p, 0)
                for z in ms:
                    val = mul(val, arcs[z])
                if plus(u0, mul(val, u1)) == (0, 0):
                    ordL += y - 2 * m
            assert half % 2 == 0 and all(u % 2 == 0 for u in units)
            vs.append([(half // 2 - ordL) % 2, int(ch == -1)])
            signs.append(int(ch == -1 and (half // 2 - ordL) % 2))
        if any(a[0] for a in vs):
            new[str(p)] = sorted(vs)
        if sum(signs) % 2:
            odd.append(p)
        if sum(signs) == 2:
            nbdy += 1
    assert new == {s: sorted(z) for s, z in vertical[j].items()}
    print("all vertical signs confirmed", len(new), flush=True)
    old = sorted(
        int(p) for p, rows in vertical[j].items() if sum(x * y for x, y in rows) % 2
    )
    assert odd == old, (l, i, set(odd) ^ set(old))
    print(l, i, "count", len(odd), "doubled", nbdy, flush=True)
print("support", len(allp), flush=True)
assert all(ZZ(p).is_prime(proof=True) for p in allp)
print("all proved prime")
