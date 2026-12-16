"""Finite witness of 512 distinct values in a separable fibre of the defining algebra."""

from classes import load, D
from batch import labels
from sage.all import GF, ZZ, prod

p = 1000000007
assert ZZ(p).is_prime(proof=True)
from norm import field, norm, constant

F = GF(p**8, "w", impl="pari_ffelt")


def fw(v):
    v = list(v)
    for h in (1, 2, 4, 8):
        for i in range(16):
            if not i & h:
                v[i], v[i ^ h] = v[i] + v[i ^ h], v[i] - v[i ^ h]
    return v


def check(l, m):
    a, g, tw = load(l, m)
    TW = [F(t).sqrt() for t in tw]
    d = F(D[l])
    assert d
    r = d.sqrt()
    vals = [set(), set()]
    for z in [r, -r]:
        t = [F.one()]
        for x, y in a:
            v = F(int(x % p)) + int(y % p) * z
            assert v
            rt = v.sqrt()
            t += [v * rt for v in t]
        u = [
            fw(
                [
                    (F(int(c[2 * i] % p)) + int(c[2 * i + 1] % p) * z) * v
                    for i, v in enumerate(t)
                ]
            )
            for c in g
        ]
        for j in range(16):
            rr = [col[j].sqrt() for col in u]
            assert all(rr)
            for k, scale in enumerate(([1] * 4, TW)):
                sums = [F(1)]
                for v, s in zip(rr, scale):
                    y = v * s
                    sums = [b + y for b in sums] + [b - y for b in sums]
                vals[k].update(sums)
    assert all(len(v) == 512 and F.zero() not in v for v in vals), (
        l,
        m,
        list(map(len, vals)),
    )
    out = [int(prod(v)) for v in vals]
    assert out == [
        int(norm(*field(l, m, k), constant(1), [1] * 4, mod=p)) for k in (0, 16)
    ]
    return out


if __name__ == "__main__":
    for l, m in labels():
        print(l, m, *check(l, m), flush=True)
