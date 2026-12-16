"""Recompute the two failures by multiplying 512 conjugate values in finite fields."""

from sage.all import GF, ZZ, prod
from gmpy2 import legendre
from classes import D, load
from norm import field, constant
from extend import adjusted, elements
from predict import beta
from audit import trials


def check(p, source, expect):
    assert ZZ(p).is_prime(proof=True)
    F = GF(p**8, "z", impl="pari_ffelt")

    def images(f, h, c):
        if source is trials:
            T, G = field(*f, [(1, 0), (2, 0)] if f == (0, 0, 16) else [])
        else:
            T, G, _ = adjusted(f)
        l, m, k = f
        a, _, _ = load(l, m)
        r = F(D[l]).sqrt()
        for d in [r, -r]:
            roots = [(F(int(x % p)) + int(y % p) * d).sqrt() for x, y in a]

            def values(v):
                if not isinstance(v, list):
                    v = constant(v)
                vals = [F(int(x % p)) + int(y % p) * d for x, y in zip(v[::2], v[1::2])]
                for i, u in enumerate(roots):
                    b = 1 << i
                    for j in range(16):
                        if j & b:
                            continue
                        x, y = vals[j], vals[j + b] * u
                        vals[j], vals[j + b] = x + y, x - y
                return vals

            for w in zip(*map(values, [h] + c + G)):
                vals = [w[0]]
                for t, g in zip(w[1:5], w[5:]):
                    z = t * g.sqrt()
                    vals = [y + z for y in vals] + [y - z for y in vals]
                yield from vals

    res = [int(y % p) for y in beta()]
    for name, f, h, c, _ in source():
        v = list(images(f, h, c))
        assert len(v) == 512
        x = int(prod(v))
        assert x
        for i in range(4):
            if name == "neg" or name.endswith("-" + str(i)):
                res[i] = res[i] * x % p
    assert res == expect and all(legendre(y, p) == -1 for y in res)
    print(p, res, "all four nonsquare")


if __name__ == "__main__":
    check(37, trials, [31, 13, 31, 8])
    check(5167, elements, [4105, 4321, 155, 3686])
