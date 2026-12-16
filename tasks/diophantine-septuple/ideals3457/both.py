"""Odd valuations which rule out individual factors in the degree-16 step."""

import json
import math
import sys

from gmpy2 import lcm, legendre, mpq, mpz, remove
from next_step import multipliers
from octic import HERE, model

from obstruction import newton

if not __debug__:
    raise SystemExit("Enable assertions.")


def common(coords):
    x = [mpq(t) for c in coords for t in c]
    m = mpz(1)
    for t in x:
        m = lcm(m, t.denominator)
    return m, [mpz(t * m) for t in x]


def orders(i, p, r, s, co):
    d, a, _, _ = model(i)
    x, y = map(int, a[1])
    assert (
        (r * r - d) % p == 0
        and (s * s - x - r * y) % p == 0
        and 0 < r < p
        and 0 < s < p
    )
    L, C = co
    m = p
    while True:
        m = m * m
        r = newton(d, r, m)
        s = newton(x + y * r, s, m)
        u = (C[0] + C[1] * r) % m
        v = (C[2] + C[3] * r) * s % m
        vals = [(u + v) % m, (u - v) % m]
        if all(vals):
            return tuple(int(remove(t, p)[1]) - int(remove(L, p)[1]) for t in vals)


def exclusions(i, h, cs, places):
    found = {}
    _, a, _, _ = model(i)
    for p, r, roots in places:
        assert 2 < p <= 1000000 and all(p % q for q in range(2, math.isqrt(p) + 1))
        b = int(a[0][0]) + r * int(a[0][1])
        c = int(a[h][0]) + r * int(a[h][1])
        assert legendre(b, p) == -1 and legendre(c, p) != 0
        pos = 0 if legendre(c, p) == -1 else 1
        if pos in found:
            continue
        s = roots[1][0]
        vs = orders(i, p, r, s, cs)
        if (vs[0] - vs[1]) % 2 == 0:
            continue
        for e, q in enumerate(vs):
            if q % 2:
                found[pos] = [p, r, (-1) ** e * s % p, q, vs[1 - e]]
                break
        if len(found) == 2:
            break
    return found


def main():
    data = json.loads((HERE / "corrected.json").read_text())
    out = {}
    for i in range(13):
        for j in range(4):
            for h, c in multipliers(i, j, data).items():
                pair = exclusions(i, h, common(c), data[f"{i}-{j}-0"][1])
                assert set(pair) == {0, 1}
                out[f"{i}-{j}-{h}"] = [pair.get(a) for a in [0, 1]]
    save = HERE / "both.json"
    if sys.argv[1:] == ["--write"]:
        save.write_text(json.dumps(out, indent=1) + "\n")
    assert json.loads(save.read_text()) == out
    ps = {r[0] for z in out.values() for r in z if r}
    print("Systems with both single norms excluded", sum(all(z) for z in out.values()))
    print(
        "Odd witnesses",
        sum(sum(map(bool, z)) for z in out.values()),
        "primes",
        len(ps),
        "maximum",
        max(ps),
    )
    print("Example 0-0-2", out["0-0-2"])


if __name__ == "__main__":
    main()
