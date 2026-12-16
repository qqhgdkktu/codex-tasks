"""Recompute the locally constant signs after a single global change of scale."""

import json
from functools import lru_cache
from vertical import Residues, charts, factors, here, read, pair
from check_vertical import run as ideal_check

if not __debug__:
    raise RuntimeError("Enable assertions")
S = set(read("sixteen3457/data/midnorm.json")["P"][1:181])
assert len(S) == 180


@lru_cache(None)
def correction(m, i):
    path = here / "corrections" / f"{m}-{i}.json"
    coeffs = json.loads(path.read_text())
    assert len(coeffs) == len(factors(m, i))
    return [(f[0], list(map(pair, z))) for f, z in zip(factors(m, i), coeffs)]


def change(A, m, i, comps, rows):
    data = correction(m, i)
    emb = {r: [(M, A.embed(r, z)) for M, z in data] for r in set(t[0] for t in comps)}
    result = []
    assert len(comps) == len(rows)
    for (r, mask, br, h, inert), line in zip(comps, rows):
        _, _, _, v, ns, a, b, sign = line
        d = 0
        for M, co in emb[r]:
            c, x = A.evaluate(co, [br[0], br[M]])
            d += A.val(x) - c
        parity = (a - b + d) % 2
        if A.p not in S:
            assert not parity, (A.p, m, i, r % A.p, mask)
        value = (-1) ** (ns * parity)
        assert value == sign * (-1) ** (d * ns % 2)
        result.append((d, parity, value))
    return result


def check_ideals():
    for m in charts:
        for i in range(4):
            ideal_check(
                here.parents[1],
                here / f"{m}-{i}.zip",
                here / "corrections" / f"{m}-{i}.json",
            )


if __name__ == "__main__":
    check_ideals()
    print("All vertical factors checked. Run run.py to evaluate the selected places.")
