"""Cross-check all restricted classes against common rational values and global quadratic constants."""

from combine import *
from vertical import delta
from gmpy2 import legendre
from sage.all import hilbert_symbol
import sys

k0 = [int(d), int(e)]
BB = [
    [(int(x), int(y)) for x, y in read(T / f"tower3457/detection/basis-{l}-100.json")]
    for l in range(2)
]


def pp(x, p):
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v, x


def loc(k, p, t, x, y):
    if not p:
        return (
            int(x < 0) ^ (int(x * x < k * y * y) if x * y * t < 0 else 0)
            if x
            else int(y * t < 0)
        )
    if t:
        v = 0
        z = t
        n = p
        while (x + z * y) % n == 0:
            v += 1
            n *= p
            z = (z - (z * z - k) * pow(2 * z, -1, n)) % n
        a = (x + z * y) // (p**v)
    elif k % p == 0:
        q, a = pp(x, p) if x else (10**5, 1)
        s, b = pp(y, p) if y else (10**5, 1)
        if q <= s:
            v, u = 2 * q, a
        else:
            v, u = 2 * s + 1, b
        a = u * (k // p) ** (v // 2)
    else:
        v = 0
        while x % p == 0 and y % p == 0:
            x //= p
            y //= p
            v += 1
        a = x * x - y * y * k
    assert a % p
    return (v % 2) * 2 + int(legendre(a, p) < 0)


@lru_cache(None)
def forms(l, p, b):
    K, L = fld(l, p)
    z = L[b]
    if p == 2:
        classes2 = classes(K, z)

        def chi(g):
            return next(i for i, v in enumerate(classes2) if (g / v).is_square())

        V = [chi(x + y * z) for x, y in BB[l]]
        Q = [chi(K(x)) for x in (-1, 2, 5)]
        Z = [chi(K(delta(1 << j, i))) for i in range(4) for j in range(4)]
        return V, Q, Z
    t = 0 if p and K.degree() > 1 else int(z.residue(1)) if p else (1 if z > 0 else -1)
    V = [loc(k0[l], p, t, x, y) for x, y in BB[l]]
    Q = (
        [loc(k0[l], p, t, -1, 0)]
        if not p
        else [
            loc(k0[l], p, t, x, 0)
            for x in (next(q for q in range(2, 200) if legendre(q, p) < 0), p)
        ]
    )
    return V, Q, []


def pack(a):
    return sum(int(q) << i for i, q in enumerate(a))


def place_forms(row):
    p, m, b, src, h, g, mu, w, signs, dy, norms = row
    l = groups[m]["l"]
    V, Q, Z = forms(l, p, b)

    def bit(v, q):
        return (v & q).bit_count() % 2

    if p == 2:
        K, r, A, z = get(m, p, b)
        cls = classes(K, r)
        vecs = [next(i for i, v in enumerate(cls) if (g / v).is_square()) for g in A]
        for q in range(1, 16):
            if all(not bit(a, q) for a in vecs):
                yield (
                    pack(bit(a, q) for a in V),
                    pack(bit(a, q) for a in Q),
                    pack(bit(a, q) if l else 0 for a in Z),
                    pack(bit(a, q) for a in h),
                )
        return
    if src == "vertical":
        cols = [(2, 1)]
    elif not p:
        cols = [(1, 1)]
    elif not norms:
        cols = [(1, 1), (2, 2)]
    elif norms[0] == 1:
        cols = [(2, 2)]
    else:
        cols = [(1 + 2 * (norms[0] & 1), 1)]
    for q, j in cols:
        yield (
            pack(bit(a, q) for a in V),
            pack(bit(a, q) for a in Q),
            0,
            pack(bit(a, j) for a in w),
        )


def solve(rows, check=True):
    off = 0
    idx = {}
    for m in groups:
        idx[m] = off
        off += len(BB[groups[m]["l"]])
    baseq = off
    pos = {}
    for p in P:
        pos[p] = off
        off += 3 if p == 2 else 1 if not p or p not in old else 2
    H = {}
    bad = []
    n = 0

    def add(u, v, t):
        while u:
            j = u.bit_length() - 1
            if j not in H:
                H[j] = (u, v, t)
                return
            x, y, k = H[j]
            u ^= x
            v ^= y
            t ^= k
        if t or v:
            bad.append([t, v])

    for row in rows:
        p, m, b, src = row[:4]
        for a, q, t, v in place_forms(row):
            if p not in old and p:
                q &= 1
            add((a << idx[m]) ^ (q << pos[p]), v, t)
            n += 1
    print(
        "rows",
        n,
        "rank",
        len(H),
        "residuals",
        len(bad),
        "nondeck",
        sum(t == 0 and v != 0 for t, v in bad),
    )
    choices = [
        c
        for c in range(16)
        if all(
            pack(((x >> (4 * i)) & c).bit_count() % 2 for i in range(4)) == y
            for x, y in bad
        )
    ]
    print("possible deck at two", choices, "first residuals", bad[:4])
    if check:
        assert choices == list(range(16)) and n == 2906 and len(H) == 2360 and not bad

    def reduce(u):
        v = t = 0
        while u:
            j = u.bit_length() - 1
            if j not in H:
                return None
            x, y, k = H[j]
            u ^= x
            v ^= y
            t ^= k
        return (v, t)

    def rational_targets(M):
        targets = [0] * 4
        for p in [0] + sorted(old):
            if not p:
                B = [-1]
            elif p == 2:
                B = [-1, 2, 5]
            else:
                B = [next(q for q in range(2, 200) if legendre(q, p) < 0), p]
            for j, x in enumerate(B):
                weights = xor(
                    [int(hilbert_symbol(delta(M, i), x, p or -1) < 0) for i in range(4)]
                )
                for i, v in enumerate(weights):
                    if v:
                        targets[i] |= 1 << (pos[p] + j)
        return targets

    basis = [rational_targets(1 << j) for j in range(7)]

    def combine_mask(M):
        z = [0] * 4
        for j in range(7):
            if M >> j & 1:
                z = [x ^ y for x, y in zip(z, basis[j])]
        return z

    targets = combine_mask(112)
    assert targets == rational_targets(112)
    available = [
        M for M in range(1, 128) if all(reduce(x) is not None for x in combine_mask(M))
    ]
    print("Nonempty masks with all four targets determined", available)
    if check:
        assert available == [112]
    Z = list(map(reduce, targets))
    print("target reductions", Z)
    if check:
        assert Z == [(7, 0), (9, 0), (1, 0), (11, 0)]
        signs = {
            sum(
                (v >> i & 1) ^ (((t >> (4 * i)) & c).bit_count() % 2)
                for i, (v, t) in enumerate(Z)
            )
            % 2
            for c in choices
        }
        assert len(signs) == 1
        print(
            "Global sign from independent rational equations", (-1) ** next(iter(signs))
        )
        assert signs == {sum(sum(x[8]) for x in rows) % 2}


if __name__ == "__main__":
    solve(read(Path(sys.argv[1])), len(sys.argv) == 2)
