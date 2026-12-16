import json

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
from zipfile import ZipFile
from gmpy2 import mpz, legendre, remove
from batch import BASE, HERE

rd = lambda p: json.loads((BASE / p).read_text())
D = {int(i): int(p["d"]) for i, p in rd("fibres3457/points.json").items()}
W = rd("fibres3457/weights.json")
dct = rd("unbounded/genus2/certificates/fast_cert.json")["selmer"]
S = sorted(dct["support"])


def extra():
    ps = set()
    for c, x, y, z, q in W.values():
        u = abs(c * q)
        for p in S:
            while not u % p:
                u //= p
        for p in range(3, 2400, 2):
            if not u % p:
                ps.add(p)
                while not u % p:
                    u //= p
        assert u == 1
    assert len(ps) == 165
    return sorted(ps)


E = extra()


def load(l, m):
    with ZipFile(HERE / f"models-{l}.zip") as z:
        r = json.loads(z.read(f"{l}-{m}.json"))
    assert r["l"] == l and r["m"] == m and r["d"] == D[l]
    return (
        [tuple(map(mpz, p)) for p in r["a"]],
        [[mpz(v, 16) for v in q] for q in r["g"]],
        r["twist"],
    )


def square(x, p):
    return x % 8 == 1 if p == 2 else legendre(x, p) == 1


def bit(x, p):
    assert x
    a, v = remove(x, p)
    return (
        4 * (v % 2) + int(a % 8) // 2
        if p == 2
        else 2 * (v % 2) + int(legendre(a, p) < 0)
    )


def root(x, p, n):
    if p == 2:
        assert x % 8 == 1 and n >= 3
        r = mpz(1)
        for k in range(3, n):
            if ((x - r * r) >> k) & 1:
                r += 1 << (k - 1)
        return r
    from sympy.ntheory.residue_ntheory import sqrt_mod

    z = mpz(sqrt_mod(int(x % p), int(p)))
    k = 1
    while k < n:
        k = min(k * 2, n)
        t = mpz(p) ** k
        z = (z - (z * z - x) * pow(2 * z, -1, t)) % t
    assert z * z % t == x % t
    return z
