"""Check representatives of the four observed characters for each S3457 mask.

Usage: python3 check_classes.py TASK_ROOT SIGN_DIRECTORY FACTOR_DIRECTORY
The SIGN_DIRECTORY holds chi-<m>.json, the FACTOR_DIRECTORY holds <m>-<i>.json.
Run with assertions enabled and gmpy2. Sage is not needed.
"""

from pathlib import Path
from math import prod
from collections import Counter
import importlib.util
import json
import sys
from gmpy2 import mpz, mpq, lcm, legendre

if not __debug__:
    raise SystemExit("Enable assertions")


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def read(path):
    return json.loads(path.read_text())


def parity(V, K, rad, record):
    """Check all valuations away from S by ideals in the quadratic base."""
    j, h, *co = record
    assert 0 < j < 16 and 0 <= h < 16 and h != j
    A, B, C, D = map(V.pair, co)
    a, b = rad[j], rad[h]
    k = K.mul
    I = K.ideal
    S = I(a).root()
    T = I(b).root()

    def nm(x, y):
        return V.sub(k(x, x), k(a, k(y, y)))

    def lower(x, y):
        if not any(x):
            return S * I(y)
        if not any(y):
            return I(x)
        return I(x) + S * I(y)

    if not h:
        assert not any(C) and not any(D)
        I(nm(A, B)).root()
        lower(A, B).root()
        return

    # L = (A+B sqrt(a))^2 - b(C+D sqrt(a))^2.
    x = V.sub(k(A, A), k(b, k(C, C)))
    y = V.sub(k(B, B), k(b, k(D, D)))
    L0 = V.add(x, k(a, y))
    L1 = V.scale(V.sub(k(A, B), k(b, k(C, D))), 2)
    I(nm(L0, L1)).root()
    lower(L0, L1).root()

    # Minima and sums for (A+B sqrt(a)) + sqrt((b))(C+D sqrt(a)).
    J = I(nm(A, B)) + I(k(b, nm(C, D)))
    mixed = V.sub(k(A, C), k(a, k(B, D)))
    if any(mixed):
        J = J + T * I(mixed)
    J.root()
    (lower(A, B) + T * lower(C, D)).root()


def integer_coefficients(K, rad, record):
    """Convert to integral coordinates on the basis e_0,e_j,e_h,e_{j xor h}."""
    j, h, *co = record
    A, B, C, D = [tuple(map(mpq, z)) for z in co]
    out = [(0, A), (j, B)]
    if h:
        k = rad[j & h]
        # Multiply D by the common product of the two monomials.
        z = K.mul(D, k)
        out.extend([(h, C), (j ^ h, z)])
    L = mpz(1)
    for _, c in out:
        for x in c:
            L = lcm(L, x.denominator)
    return L, [(j, mpz(x * L), mpz(y * L)) for j, (x, y) in out]


def monomials(roots, q):
    out = [1]
    for r in roots:
        out.extend([x * r % q for x in out])
    return out


def lift(sample, rad0, k, q):
    p, t, roots = sample
    t = mpz(t)
    roots = list(map(mpz, roots))
    mod = mpz(p)
    while mod < q:
        mod *= mod
        t = (t + k * pow(t, -1, mod)) * pow(mpz(2), -1, mod) % mod
        out = []
        for r, (x, y, d) in zip(roots, rad0):
            a = (x + y * t) * pow(mpz(d), -1, mod) % mod
            r = (r + a * pow(r, -1, mod)) * pow(mpz(2), -1, mod) % mod
            assert r * r % mod == a
            out.append(r)
        roots = out
    assert (t * t - k) % mod == 0
    return t, monomials(roots, mod)


def local_bit(sample, coeff, mon, signs, rad0, k, stats):
    """Residue of the unit part of the integral numerator. Denominators cancel."""
    p, t, roots = sample
    L, terms = coeff
    mod = p
    while True:
        z = sum(signs[j] * ((x + t * y) % mod) * mon[j] for j, x, y in terms) % mod
        if z:
            break
        stats["lifts"] += 1
        mod = mpz(mod) ** 2
        if mod.bit_length() > 32768:
            raise ArithmeticError("Increase Hensel precision")
        t, mon = lift(sample, rad0, k, mod)
    v = 0
    while not z % p:
        z //= p
        v += 1
    while not L % p:
        L //= p
        v -= 1
    assert v % 2 == 0
    return int(legendre(z, p) < 0)


def characters(V, K, rad, rad0, rows, factors, i, stats):
    for rec in factors:
        parity(V, K, rad, rec)
        stats["quadratic" if rec[1] else "linear"] += 1
    coeffs = [integer_coefficients(K, rad, rec) for rec in factors]
    sign_table = [[(-1) ** ((j & s).bit_count()) for j in range(16)] for s in range(16)]
    # A factor has at most four distinct conjugates. Group the equal restrictions.
    partitions = []
    for j, h, *_ in factors:
        table = {}
        for s in range(16):
            pair = sign_table[s][j], sign_table[s][h]
            table.setdefault(pair, [sign_table[s], 0])
            table[pair][1] |= 1 << s
        assert len(table) == (4 if h else 2)
        partitions.append(list(table.values()))
    for p, t, roots, expected in rows:
        mon = monomials(roots, p)
        y = 0
        for co, groups in zip(coeffs, partitions):
            for signs, mask in groups:
                if local_bit((p, t, roots), co, mon, signs, rad0, K.k, stats):
                    y ^= mask
        assert y ^ expected[i] in (0, 65535), (p, t, i, y, expected[i])
        stats["rows"] += 1
        stats["comparisons"] += 15


def run(root, input_dir, output_dir, masks=None):
    tower = root / "tower3457"
    D = module("detection", tower / "detection/check.py")
    V = module("vertical_parity", tower / "projectors/check_vertical.py")
    S = read(root / "sixteen3457/data/midnorm.json")["P"][1:181]
    D.support(S)
    source = read(root / "rank3457/quadratic/twistpt.json")
    sel = read(root / "unbounded/genus2/certificates/fast_cert.json")["selmer"]
    assert set(map(int, sel["support"])) <= set(S)
    stats = Counter()
    for l, group in enumerate([D.MASKS[:3], D.MASKS[3:]]):
        k = int(source[l]["d"])
        basis, n = D.rational_basis(k, S, l)
        K = V.Field(k, S)
        for m in group:
            if masks and m not in masks:
                continue
            rows = read(input_dir / f"chi-{m}.json")
            rad0 = D.radicands(m, sel, source[l])
            assert len(rad0) == 4
            rad = [(mpq(1), mpq(0))]
            for x, y, d in rad0:
                a = mpq(x, d), mpq(y, d)
                K.ideal(a).root()
                rad += [K.mul(c, a) for c in rad]
            D.obstruction(k, rad0)
            D.verify(k, rad0, basis, S, n, [(p, t) for p, t, r, z in rows])
            for p, t, r, z in rows:
                assert len(r) == len(z) == 4
                assert all(isinstance(a, int) and 0 < a < p for a in r)
                assert all(isinstance(a, int) and 0 <= a < 65536 for a in z)
                assert all(
                    (u * u * d - x - t * y) % p == 0 for u, (x, y, d) in zip(r, rad0)
                )
            for i in range(4):
                factors = read(output_dir / f"{m}-{i}.json")
                characters(V, K, rad, rad0, rows, factors, i, stats)
                print(
                    "verified",
                    m,
                    i,
                    len(factors),
                    "factors",
                    len(rows),
                    "rows",
                    flush=True,
                )
    if not masks:
        assert stats == dict(
            quadratic=614, linear=279, rows=8936, comparisons=134040, lifts=124
        )
    print("total", dict(stats))
    return stats


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:4]), list(map(int, sys.argv[4:])))
