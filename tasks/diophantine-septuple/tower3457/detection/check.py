"""Finite detection of S-supported square classes on the seven S3457 fields.

Run python3 -B check.py PATH_TO_TASK_ROOT. Only the standard library is used.
"""

from fractions import Fraction
from itertools import combinations_with_replacement
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import json
import sys

if not __debug__:
    raise SystemExit("Enable assertions")

HERE = Path(__file__).resolve().parent
MASKS = (47, 50, 38, 34, 37, 43, 42)


def read(path):
    return json.loads(path.read_text())


def trial_prime(p):
    return p == 2 or p > 2 and p % 2 and all(p % q for q in range(3, isqrt(p) + 1, 2))


def support(S):
    # For the two largest primes, exhibit an element of exact order p-1.
    large = {
        13234170386381156402005167672137: (
            3,
            [2] * 3 + [3323, 24015007, 52460087, 395152441331],
        ),
        72894889972573232047641185365727191: (
            15,
            [2, 3, 3, 5, 633013, 10061771, 1725571391, 73694416687],
        ),
    }
    assert len(S) == len(set(S)) == 180 and 2 in S
    for p in S:
        if p in large:
            g, qs = large[p]
            assert prod(qs) == p - 1 and all(trial_prime(q) for q in set(qs))
            assert pow(g, p - 1, p) == 1
            assert all(pow(g, (p - 1) // q, p) != 1 for q in set(qs))
        else:
            assert p < 2**32 and trial_prime(p)


def add_row(table, row):
    while row:
        i = row.bit_length() - 1
        if i not in table:
            table[i] = row
            return True
        row ^= table[i]
    return False


def square(n):
    return n >= 0 and isqrt(n) ** 2 == n


def outside(n, multiple):
    n = abs(n)
    assert n
    while (d := gcd(n, multiple)) > 1:
        n //= d
        multiple = d
    return n


def supported(k, z, multiple):
    x, y, d = z
    m = gcd(x, y)
    assert m and d > 0
    assert square(outside(m * d, multiple))
    assert square(outside((x // m) ** 2 - k * (y // m) ** 2, multiple))


def rational_basis(k, S, idx):
    assert k > 1 and k % 4 in (2, 3) and prod(p for p in S if not k % p) == k
    b = [tuple(map(int, z)) for z in read(HERE / f"basis-{idx}-100.json")]
    for x, y in b:
        supported(k, (x, y, 1), prod(S))
    # Bound the image of the norm by odd rational Hilbert symbols.
    norms = {}
    for p in S:
        if p == 2:
            continue
        a = int(not k % p)
        b0 = leg(k // (p**a), p)
        t = int(p % 4 == 3)
        row = 0
        for j, q in enumerate([-1] + S):
            c = int(q == p)
            h = leg(q // (p**c), p)
            row |= ((a * h + c * b0 + a * c * t) % 2) << j
        add_row(norms, row)
    n = len(S) + len(S) + 1 - len(norms)
    print("base", idx, "norm rank", len(norms), "dimension bound", n)
    return b, n


def leg(x, p):
    s = pow(x, (p - 1) // 2, p)
    assert s in (1, p - 1)
    return int(s != 1)


def radicands(m, sel, src):
    # Use the same signed squarefree representatives as for the projectors.
    out = []
    for i, v in enumerate(src["alpha"][:4]):
        x, y = map(Fraction, v)
        d = lcm(x.denominator, y.denominator)
        n = prod(int(z["coords"][i]) for j, z in enumerate(sel["basis"]) if m >> j & 1)
        assert n
        t = -1 if n < 0 else 1
        for p in map(int, sel["support"]):
            while n % p == 0:
                n //= p
                t = t // p if t % p == 0 else t * p
        assert square(abs(n))
        out.append((int(x * d) * t, int(y * d) * t, d))
    return out


def unit(x, p):
    assert x
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v, x


def local(k, p, root, z):
    x, y, d = z
    vd, ud = unit(d, p)
    if root is None:
        # Inert, residue field of order p^2.
        v = 0
        while not x % p and not y % p:
            x //= p
            y //= p
            v += 1
        return (v - vd) % 2, leg(x * x - k * y * y, p)
    # Split, lift the indicated root until a unit is visible.
    t, mod, v = root, p, 0
    while (x + t * y) % mod == 0:
        mod *= p
        t = (t - (t * t - k) * pow(2 * t, -1, mod)) % mod
        v += 1
    u = (x + t * y) // (mod // p)
    return (v - vd) % 2, leg(u * ud, p)


def obstruction(k, A):
    # Pivots for the ten inertia/Frobenius relations.
    basis = {}
    places = []
    pairs = list(combinations_with_replacement(range(4), 2))
    for p in range(3, 90, 2):
        if not trial_prime(p) or k % p == 0:
            continue
        roots = [r for r in range(p) if (r * r - k) % p == 0] or [None]
        for t in roots:
            q = int(t is not None and p % 4 == 3)
            chars = [local(k, p, t, z) for z in A]
            row = 0
            for j, (r, s) in enumerate(pairs):
                a, b = chars[r]
                c, d = chars[s]
                row |= ((a * d + b * c + q * a * c) % 2) << j
            if add_row(basis, row):
                places.append([p, t, row])
    assert len(basis) == 10
    return places


def generator(k, A, b, S, n):
    # Retain exactly one full-rank set of fully split base primes.
    basis = {}
    points = []
    for p in range(100003, 1000000, 4):
        if p in S or not trial_prime(p) or leg(k, p):
            continue
        root = pow(k, (p + 1) // 4, p)
        for t in [root, p - root]:
            if any(not (x + t * y) * d % p or leg((x + t * y) * d, p) for x, y, d in A):
                continue
            if any(not (x + t * y) % p for x, y in b):
                continue
            row = sum(leg(x + t * y, p) << j for j, (x, y) in enumerate(b))
            if add_row(basis, row):
                points.append([p, t])
                if len(basis) == n - 4:
                    return points
    raise ArithmeticError("insufficient split samples")


def verify(k, A, b, S, n, pts):
    H = {}
    assert len(pts) == n - 4
    for p, t in pts:
        assert 100000 < p < 1000000 and trial_prime(p) and p not in S
        assert (t * t - k) % p == 0
        assert all(not leg((x + t * y) * d, p) for x, y, d in A)
        row = sum(leg(x + t * y, p) << j for j, (x, y) in enumerate(b))
        assert add_row(H, row)
    assert len(H) == n - 4


def run(root, generate=False):
    S = read(root / "sixteen3457/data/midnorm.json")["P"][1:181]
    support(S)
    sel = read(root / "unbounded/genus2/certificates/fast_cert.json")["selmer"]
    assert set(map(int, sel["support"])) <= set(S)
    src = read(root / "rank3457/quadratic/twistpt.json")
    path = HERE / "samples.json"
    probes = {} if generate else read(path)
    total = 0
    for l, masks in enumerate((MASKS[:3], MASKS[3:])):
        k = int(src[l]["d"])
        b, n = rational_basis(k, S, l)
        for m in masks:
            A = radicands(m, sel, src[l])
            assert len(A) == 4
            for z in A:
                supported(k, z, prod(S))
            pivots = obstruction(k, A)
            if generate:
                probes[str(m)] = {"inertia": pivots, "split": generator(k, A, b, S, n)}
            assert probes[str(m)]["inertia"] == pivots
            pts = probes[str(m)]["split"]
            verify(k, A, b, S, n, pts)
            print(
                "mask",
                m,
                "local rank",
                len(pivots),
                "split rank",
                len(pts),
                "largest p",
                max(p for p, t in pts),
            )
            total += len(pts)
    assert set(probes) == set(map(str, MASKS))
    if generate:
        path.write_text(json.dumps(probes, separators=(",", ":")) + "\n")
    print("total", total, "base places and", 16 * total, "places of the marked fields")


if __name__ == "__main__":
    run(Path(sys.argv[1]), "--generate" in sys.argv)
