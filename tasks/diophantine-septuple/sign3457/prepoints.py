"""Build all requested evaluations at the same local point of X."""

import json
import os
import pickle
from pathlib import Path

from common import adj
from linear import BB, groups
from second import pointdata, solvepoint

src = Path(os.environ["T"])
sol = json.loads((src / "lift3457/data/candidates.json").read_text())
from sage.all import prod


def ref(m, i, r):
    l = groups[m]["l"]
    return prod(BB[l][j][0] + r * BB[l][j][1] for j in sol["generators"][str(m)][i])


def valc(m, i, r, M):
    return prod(
        a + r * b + (c + r * d) * M[j] + ((e + r * f) + (h + r * k) * M[j]) * M[z]
        for j, z, (a, b), (c, d), (e, f), (h, k) in adj(m, i)
    )


def store_points(p, req, high=1):
    pts, _, allvals = solvepoint(p, [(m, b, []) for m, b in req], high)
    for pt, row in zip(pts, allvals):
        for m, v in row.items():
            r = pt[1]
            data = pointdata(p, pt, m, v)
            b, mask, idx, D, M, Y, z, al = data
            assert (m, b) in req
            pickle.dump((p, m, r, data), open(f"pt{p}-{m}-{b}-{high}.pkl", "wb"))
