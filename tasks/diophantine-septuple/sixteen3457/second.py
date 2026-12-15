from shift import install
from pairing import places, small
from direct import direct
from precompute import dat
from sage.all import ZZ
from solve import encode, local
import json

install()
coeff = encode(json.load(open("solution.json"))["coeff"])
D = {}
for p in [0] + small:
    rows = []
    for pt in places(p, True):
        l, *_ = pt
        row = []
        for i in range(4):
            t, b = dat(pt, direct(pt, i, real=not p), p)
            row.append(b)
        rows.append([l, t, row])
    H, rhs = local(ZZ(p), rows)
    assert H * coeff == rhs, p
    D[str(p)] = rows
assert len(D) == 77
print("The eight shifted constants also pass the second evaluation at all 77 places.")
json.dump(dict(places=D), open("local2.json", "w"))
