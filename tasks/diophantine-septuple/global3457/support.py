"""Rebuild intermediate norms and all real and odd-place weights using integers."""

from pathlib import Path
from math import gcd, isqrt, prod
from collections import defaultdict
from functools import lru_cache
import sys, json
from table import hs

if not __debug__:
    raise SystemExit("Enable assertions")
here = Path(__file__).resolve().parent
root = here.parent
sys.path.insert(0, str(root / "tower3457/detection"))
import check as D


def read(s):
    return json.loads((root / s).read_text())


def square(n):
    assert n > 0 and isqrt(n) ** 2 == n


@lru_cache(None)
def roots(k, p):
    if not p:
        return [1, -1]
    if not k % p:
        return [0]
    if D.leg(k, p):
        return [None]
    # Tonelli-Shanks, with each root checked.
    a = p - 1
    t = 0
    while a % 2 == 0:
        t += 1
        a //= 2
    z = 2
    while not D.leg(z, p):
        z += 1
    u = pow(z, a, p)
    r = pow(k, (a + 1) // 2, p)
    b = pow(k, a, p)
    while b != 1:
        j = 1
        w = b * b % p
        while w != 1:
            w = w * w % p
            j += 1
        assert j < t
        f = pow(u, 1 << (t - j - 1), p)
        r = r * f % p
        u = f * f % p
        b = b * u % p
        t = j
    assert (r * r - k) % p == 0
    return [r, p - r]


def label(k, p, t, z):
    a, b, d = z
    if not p:
        assert d > 0
        if not a:
            return int(t * b < 0)
        return int(a < 0) ^ int(t * a * b < 0 and a * a < k * b * b)
    if t != 0:
        u, v = D.local(k, p, t, z)
        return 2 * u + v
    # In the ramified completion use sqrt(k) as uniformizer.
    v, c = D.unit(d, p)
    ax, x = D.unit(a, p) if a else (10**9, 1)
    by, y = D.unit(b, p) if b else (10**9, 1)
    j, h = (2 * ax, x) if ax <= by else (2 * by + 1, y)
    return 2 * (j % 2) + D.leg(h * c * pow(k // p, (v + j // 2), p), p)


def check():
    data = read("sixteen3457/data/midnorm.json")
    src = read("rank3457/quadratic/twistpt.json")
    sel = read("unbounded/genus2/certificates/fast_cert.json")["selmer"]
    old = data["P"][1:]
    S = old[:180]
    D.support(S)
    assert len(set(old)) == len(old) == 730 and all(
        p < 2**32 and D.trial_prime(p) for p in old[180:]
    )
    M = prod(old)
    more = set()
    H = {}
    norms = [1] * 4
    n = 0
    for chart in data["charts"]:
        l, m = chart["l"], chart["m"]
        k = int(src[l]["d"])
        assert prod(p for p in S if not k % p) == k
        A = D.radicands(m, sel, src[l])
        B = []
        for i, z in enumerate(chart["items"]):
            a, b = int(z["x"]), int(z["y"])
            X, Y = 1, 0
            for row in z["terms"]:
                x, y, t, c = map(int, row)
                assert t and c and x * x - k * y * y == t * c * c
                n += 1
                X, Y = X * x + k * Y * y, X * y + Y * x
                h = abs(t) * gcd(x, y, c)
                while (g := gcd(h, M)) > 1:
                    h //= g
                if h != 1:
                    assert h < 2**32 and D.trial_prime(h)
                    more.add(h)
            assert X * b == Y * a
            square(X * a)
            norms[i] *= a * a - k * b * b
            B.append((a, b, 1))
        H[m] = k, A, B
    for i, c in enumerate(norms):
        square(
            c
            * prod(
                int(v["coords"][i]) for j, v in enumerate(sel["basis"]) if 112 >> j & 1
            )
        )
    assert len(more) == 58 and not more.intersection(old)
    places = [0] + [p for p in old if p != 2] + sorted(more)
    expected = defaultdict(list)
    actual = defaultdict(list)
    for p, m, b, I, h in read("global3457/data/needs.json"):
        if p != 2:
            expected[p, m].append((I, h))
    for m, (k, A, B) in H.items():
        for p in places:
            for t in roots(k, p):
                raw = [label(k, p, t, v) for v in B]
                h = [x ^ raw[0] ^ raw[1] ^ raw[2] ^ raw[3] for x in raw]
                if not any(h) or (p and p not in S and max(h) < 2):
                    continue
                rad = [label(k, p, t, v) for v in A]
                I = []
                if any(rad):
                    assert p and len(set(rad) - {0}) == 1
                    d = max(rad)
                    I = [rad.index(d)]
                    assert all(hs(p * p if t is None else p, d, x) == 0 for x in h)
                actual[p, m].append((I, h))
    assert actual.keys() == expected.keys()
    for key, v in actual.items():
        assert sorted(v) == sorted(expected[key]), (key, v, expected[key])
    assert sum(map(len, actual.values())) == 2251
    rows = read("global3457/data/contributions.json")
    extra = [r for r in rows if r[0] in more]
    assert len(extra) == 110 and sum(sum(r[8]) for r in extra) % 2 == 1
    print(n, "norm terms, 28 square-class identities, 4 rational products.")
    print(
        "730 listed primes and 58 further primes. All 2251 nondyadic weight rows agree up to ordering of the two branches."
    )
    print(
        "Additional 110 rows have odd total parity. Dropping them would reverse the sign."
    )


if __name__ == "__main__":
    check()
