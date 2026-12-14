"""Nonempty controls for the box sieve. Compare every primitive solution."""

import math
import subprocess
import sys
from itertools import product


def multiply(*ps):
    out = {(0, 0, 0, 0): 1}
    for terms in ps:
        a = {}
        for i, c in out.items():
            for j, d in terms.items():
                k = tuple(x + y for x, y in zip(i, j))
                a[k] = a.get(k, 0) + c * d
        out = a
    return out


def case(binary, H=33):
    # F = (a+2b-3c+5d)(2a-3b+c)(a^2+b^2+c^2+d^2).
    # D0 = (a^2+b^2)(c^2+d^2), D1 = (a^2-b^2)(c^2+d^2).
    e = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    squares = [tuple(2 * t for t in s) for s in e]
    f = multiply(
        dict(zip(e, [1, 2, -3, 5])),
        dict(zip(e, [2, -3, 1, 0])),
        dict.fromkeys(squares, 1),
    )
    v = dict.fromkeys(squares[2:], 1)
    g = multiply(dict.fromkeys(squares[:2], 1), v)
    h = multiply(dict(zip(squares[:2], [1, -1])), v)
    allterms = sorted(set(f) | set(g) | set(h))
    lines = [str(len(allterms))]
    for m in allterms:
        lines.append(
            " ".join(map(str, (*m, f.get(m, 0), g.get(m, 0), h.get(m, 0), 0, 0, 0, 0)))
        )
    text = "\n".join(lines) + "\n"
    rng = range(-H, H + 1)
    expected = {}
    for a, b, c in product(range(H + 1), rng, rng):
        if not a and (b < 0 or (not b and c < 0)):
            continue
        r = -a - 2 * b + 3 * c
        ds = rng if 2 * a - 3 * b + c == 0 else ([r // 5] if r % 5 == 0 else [])
        for d in ds:
            if abs(d) > H or (a == b == c == 0 and d <= 0) or math.gcd(a, b, c, d) != 1:
                continue
            val = [(a * a + t * b * b) * (c * c + d * d) for t in (-1, 1)]
            expected[(a, b, c, d)] = int(
                all(y >= 0 and math.isqrt(y) ** 2 == y for y in val)
            )
    for mode in ("raw", "lift"):
        cp = subprocess.run(
            [binary, str(H), mode],
            input=text,
            text=True,
            capture_output=True,
            check=True,
        )
        got = {}
        for line in cp.stdout.splitlines():
            if line.startswith("point "):
                s = line.split()
                x = tuple(map(int, s[1:5]))
                assert x not in got and x in expected
                got[x] = int(s[6])
                assert got[x] == expected[x]
        if mode == "raw":
            assert got == expected
        assert {k for k in got if got[k]} == {k for k in expected if expected[k]}
        print(
            "control",
            mode,
            H,
            "quartic zeros reported",
            len(got),
            "diagonal square tuples",
            sum(got.values()),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    case(sys.argv[1])
