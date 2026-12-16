"""The obstruction at 223, 409 and 487. Uses standard Python only."""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from math import prod, isqrt
from zipfile import ZipFile
import sys, json

if not __debug__:
    raise SystemExit("Enable assertions")
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(100000)
root = Path(__file__).resolve().parents[2]


def read(path):
    return json.loads((root / path).read_text())


src = read("rank3457/quadratic/twistpt.json")
sel = read("unbounded/genus2/certificates/fast_cert.json")["selmer"]
S = set(read("sixteen3457/data/midnorm.json")["P"][1:181])
assert 223 in S and not {409, 487} & S
assert all(all(p % q for q in range(2, isqrt(p) + 1)) for p in (223, 409, 487))
k = int(src[0]["d"])


def selmer(m, i):
    a = prod(int(b["coords"][i]) for j, b in enumerate(sel["basis"]) if m >> j & 1)
    assert a
    f = 1 if a > 0 else -1
    for p in map(int, sel["support"]):
        v = 0
        while a % p == 0:
            a //= p
            v += 1
        if v % 2:
            f *= p
    assert isqrt(abs(a)) ** 2 == abs(a)
    return f


def embed(q, r, p, n):
    # The caller arranges that both rational denominators are p-units.
    z = Q(q[0]) + Q(q[1]) * r
    return z.numerator * pow(z.denominator, -1, p**n) % p**n


def at223():
    p = 223
    assert pow(int(src[1]["d"]), 111, p) == p - 1
    for m, j, targ in [(47, 0, (93, 151)), (50, 3, (163, 161))]:
        for r, unit in zip((83, 140), targ):
            assert (r * r - k) % p == 0
            c = src[0]["alpha"][j]
            assert all(Q(v).denominator % p for v in c)
            assert (
                selmer(m, j) * embed(c, r, p, 1) % p == unit
                and pow(unit, 111, p) == p - 1
            )
    parity = [int(selmer(112, i) % p == 0) for i in range(4)]
    assert parity == [0, 1, 1, 1]
    print("223: only mask 38 can have odd residue degree. Target parities", parity)
    return parity


def lift(a, r, p, n):
    assert (r * r - a) % p == 0 and r % p
    e = 1
    while e < n:
        e = min(2 * e, n)
        r = (r - (r * r - a) * pow(2 * r, -1, p**e)) % p**e
    assert (r * r - a) % p**n == 0
    return r


def expansions():
    hashes = read("tower3457/data/expanded-sha256.json")
    H = []
    with ZipFile(root / "tower3457/data/expanded.zip") as ar:
        for i in range(4):
            name = f"38-{i}.json"
            buf = ar.read(name)
            assert sha256(buf).hexdigest() == hashes[name]
            coef = json.loads(buf)["lift"]
            assert len(coef) == 16
            H.append([tuple(map(Q, t)) for t in coef])
    return H


def local(p, c, D, first, pattern, H):
    # Values in the unramified quadratic ring Z_p[sqrt(D)] reduced mod p^n.
    # A single p-power clears all 32 rational coordinates in each column.
    assert pow(D, (p - 1) // 2, p) == p - 1

    def val(a):
        if not a:
            return 10**6
        e = 0
        while not a % p:
            a //= p
            e += 1
        return e

    h = [max(val(v.denominator) for row in z for v in row) for z in H]
    n = max(h) + 3
    r = lift(k, c, p, n)
    mod = p**n
    rad = []
    for j, (u, v) in enumerate(first):
        co = src[0]["alpha"][j]
        assert all(Q(q).denominator % p for q in co)
        a = selmer(38, j) * embed(co, r, p, n) % mod
        assert (u == 0) != (v == 0)
        if u:
            rad.append((lift(a, u, p, n), 0))
        else:
            rad.append((0, lift(a * pow(D, -1, mod), v, p, n)))
    t = [(1, 0)]
    for x, y in rad:
        t.extend([((a * x + D * b * y) % mod, (a * y + b * x) % mod) for a, b in t])
    v = []
    for j, z in enumerate(H):
        cc = [embed((a * p ** h[j], b * p ** h[j]), r, p, n) for a, b in z]
        column = []
        for mask in range(16):
            val0 = [
                sum(
                    (-1) ** ((u & mask).bit_count()) * g * w[i]
                    for u, (g, w) in enumerate(zip(cc, t))
                )
                % mod
                for i in (0, 1)
            ]
            a = min(map(val, val0))
            assert a < n and a - h[j] in (-1, 0)
            column.append(a - h[j])
        v.append(column)
    bits = [sum((v[j][s] % 2) << j for j in range(4)) for s in range(16)]
    assert "".join(format(t, "x") for t in bits) == pattern
    faces = [bits[i] ^ bits[i + 1] ^ bits[i + 2] ^ bits[i + 3] for i in range(0, 16, 4)]
    assert len(set(faces)) == 1
    print(p, "masks", pattern, "face sums", faces)
    return faces[0]


def main():
    H = expansions()
    target = at223()
    a = local(
        409, 291, 7, [(177, 0), (94, 0), (142, 0), (114, 0)], "2004200404200420", H
    )
    b = local(487, 73, 3, [(58, 0), (0, 181), (214, 0), (0, 3)], "0811081111081108", H)
    assert (a, b) == (6, 8)
    assert [(a ^ b) >> j & 1 for j in range(4)] == target
    print("The face sums recover all four norm parities at 223.")


if __name__ == "__main__":
    main()
