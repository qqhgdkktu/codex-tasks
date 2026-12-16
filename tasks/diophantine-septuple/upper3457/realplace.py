"""One real sign correction, congruent to 1 at all designated finite places."""

from scan import load, fw, tables, D
from prescribe import sites
from norm import norm, tower_norm, field, constant
from gmpy2 import mpfr, mpz, context, sqrt
from math import prod
from pathlib import Path
import json


def find(l, m, k):
    with context(precision=23000):
        a, g, tw = load(l, m)
        roots = []
        for z in [sqrt(mpfr(D[l])), -sqrt(mpfr(D[l]))]:
            t = [mpfr(x) + mpfr(y) * z for x, y in a]
            if min(t) < 0:
                continue
            u = tables([sqrt(x) for x in t])
            cols = [
                fw(
                    [
                        (mpfr(c[2 * j]) + mpfr(c[2 * j + 1]) * z) * x
                        for j, x in enumerate(u)
                    ]
                )
                for c in g
            ]
            for s in range(16):
                q = [c[s] * b for c, b in zip(cols, tw if k else [1] * 4)]
                if min(q) < 0:
                    continue
                q = [sqrt(x) for x in q]
                roots.extend([sum(q), sum(q) - 2 * min(q)])
        vals = sorted(roots)
        x = mpz((vals[-2] + vals[-1]) / 2)
        assert vals[-2] < x < vals[-1]
    M = mpz(4 * prod(sites))
    return 1 + M * x, M


if __name__ == "__main__":
    l, m, k = 13, 2, 0
    h, c = find(l, m, k)
    t, g = field(l, m, k)
    x = norm(t, g, constant(h), [c] * 4)
    print(
        "chosen", l, m, k, "height", h.bit_length(), "norm", x.bit_length(), int(x < 0)
    )
    assert x < 0 and all(x % p == 1 for p in sites) and x % 8 == 1
    assert x % 1000000007 == tower_norm(t, g, constant(h), [c] * 4, mpz(1000000007))
    Path("real-input.json").write_text(
        json.dumps(
            {"field": [l, m, k], "constant": h.digits(16), "linear": c.digits(16)},
            indent=2,
        )
        + "\n"
    )
