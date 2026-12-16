"""Restrictions on every factorization of the 104 degree-16 targets."""

import json
import math
import sys

from both import common, orders
from gmpy2 import legendre
from next_step import multipliers
from octic import HERE, model
from sage.all import GF, prime_range

if not __debug__:
    raise SystemExit("Enable assertions.")


def pair(i, j, C, places):
    d, a, _, _ = model(i)
    vec = {h: common(C[h]) for h in (2, 3)}
    spans = {0}
    out = []
    for p, r, roots in places:
        assert 2 < p <= 1000000 and all(p % q for q in range(2, math.isqrt(p) + 1))
        syms = [int(legendre(int(x) + int(y) * r, p)) for x, y in a]
        assert syms[:2] == [-1, 1] and all(syms)
        s = roots[1][0]
        v = 0
        for k, h in enumerate((2, 3)):
            u, w = orders(i, p, r, s, vec[h])
            v |= ((u - w) % 2) << (2 * k + int(syms[h] < 0))
        if v in spans:
            continue
        spans |= {v ^ z for z in spans}
        out.append([p, r, s, v])
        if len(spans) >= 8:
            break
    need = [k for k in range(1, 16) if all((k & x).bit_count() % 2 == 0 for x in spans)]
    assert need == [15]
    for p0 in prime_range(3, 2400):
        p = int(p0)
        if legendre(d, p) != 1:
            continue
        t = int(GF(p)(d).sqrt())
        for r in sorted([t, p - t]):
            av = int(a[1][0]) + int(a[1][1]) * r
            val = 1
            for L, x in vec.values():
                if L % p == 0:
                    val = 0
                    break
                u, w = [(b + c * r) % p for b, c in zip(x[::2], x[1::2])]
                val = val * (u * u - av * w * w) % p
            if legendre(val, p) == -1:
                return out, [p, r]
    raise AssertionError((i, j, "nonsquare witness"))


def main():
    data = json.loads((HERE / "corrected.json").read_text())
    out = {}
    for i in range(13):
        for j in range(4):
            C = multipliers(i, j, data)
            pp = pair(i, j, C, data[f"{i}-{j}-0"][1])
            out[f"{i}-{j}"] = list(pp)
    print("Rows with witnesses", sum(bool(r) for w, r in out.values()))
    print("Example 0-0", out["0-0"])
    path = HERE / "independence.json"
    if sys.argv[1:] == ["--write"]:
        path.write_text(json.dumps(out, indent=1) + "\n")
    assert out == json.loads(path.read_text())


if __name__ == "__main__":
    main()
