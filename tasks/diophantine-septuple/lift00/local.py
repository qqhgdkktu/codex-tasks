"""Parity checks at split primes, using only integer arithmetic and the saved lifts."""

import json
import os
import sys
from math import isqrt, lcm
from pathlib import Path
from zipfile import ZipFile

if not __debug__:
    raise SystemExit("Assertions required")
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)
from fractions import Fraction as Q

out = Path(__file__).resolve().parent
task = Path(os.environ["T"]) if "T" in os.environ else out.parent


def read(p):
    return json.loads(Path(p).read_text())


with ZipFile(task / "upper3457/models-0.zip") as arc:
    model = json.loads(arc.read("0-2.json"))
assert read(task / "upper3457/selection.json")["fields"][0] == [0, 2, 0]
d = int(model["d"])
rad = [tuple(map(int, t)) for t in model["a"]]
g = [[int(t, 16) for t in row] for row in model["g"]]
U = {h: [Q(x) for pair in read(out / f"U{h}.json") for x in pair] for h in (2, 3)}
den = lcm(*(int(x.denominator) for z in U.values() for x in z))
integers = {h: [int(x * den) for x in z] for h, z in U.items()}


def val(x, p):
    assert x
    v = 0
    while not x % p:
        v += 1
        x //= p
    return v


def hens(x, y, m):
    r = (y - (y * y - x) * pow(2 * y, -1, m)) % m
    assert (r * r - x) % m == 0
    return r


def mono(roots, m):
    v = [1]
    for r in roots:
        v += [t * r % m for t in v]
    return v


def evals(z, r, rs, m):
    v = [(x + r * y) * a % m for x, y, a in zip(z[::2], z[1::2], mono(rs, m))]
    return [
        sum((-x if (i & s).bit_count() % 2 else x) for i, x in enumerate(v)) % m
        for s in range(len(v))
    ]


def local(br):
    p, r, *rs = br
    assert p > 2 and all(p % q for q in range(2, isqrt(p) + 1))
    assert 0 < r < p and (r * r - d) % p == 0
    assert all(0 < u < p and (u * u - x - r * y) % p == 0 for u, (x, y) in zip(rs, rad))
    gs = [evals(z, r, rs, p) for z in g]
    blocked = {
        s: next(
            (j for j, row in enumerate(gs) if pow(row[s], (p - 1) // 2, p) == p - 1),
            None,
        )
        for s in range(16)
    }
    v0 = val(den, p)
    m = p
    for _ in range(10):
        m *= m
        r = hens(d, r, m)
        rs = [hens(x + y * r, u, m) for u, (x, y) in zip(rs, rad)]
        uv = {h: evals(z, r, [rs[1], rs[0], rs[h]], m) for h, z in integers.items()}
        vv = {
            e: [
                (
                    uv[2][(s >> 1 & 1) + 2 * (s & 1) + (s & 4)]
                    + e * uv[3][(s >> 1 & 1) + 2 * (s & 1) + (s >> 1 & 4)]
                )
                % m
                for s in range(16)
            ]
            for e in [1, -1]
        }
        if all(all(v) for v in vv.values()):
            break
    else:
        raise ArithmeticError("insufficient precision")
    orders = {e: [val(x, p) - v0 for x in v] for e, v in vv.items()}
    return blocked, orders, gs


def main():
    aux = read(task / "ideals3457/factors.json")[0]["aux"]
    branches = [
        row[1:]
        for row in read(task / "ideals3457/branches.json")
        if row[0] == 0 and row[1] in aux
    ]
    got = {}
    for br in branches:
        blocked, orders, gs = local(br)
        for e, v in orders.items():
            for kind, step in [("L2", 8), ("L3", 4), ("L23", 12)]:
                slot = next(
                    (
                        (s, s ^ step)
                        for s in range(16)
                        if blocked[s] is not None
                        and blocked[s ^ step] is not None
                        and v[s] % 2
                        and v[s ^ step] % 2 == 0
                    ),
                    None,
                )
                key = f"{e:+}-{kind}"
                if slot and key not in got:
                    _a, _b = slot
                    got[key] = [
                        br,
                        [[s, v[s], blocked[s], gs[blocked[s]][s]] for s in slot],
                    ]
                    print(key, got[key], flush=True)
        if len(got) == 6:
            break
    assert len(got) == 6
    print("Both signs obstructed even after any one subfield multiplier.")


if __name__ == "__main__":
    main()
