"""Collect unscaled coefficients of the first projector from the earlier descent."""

import pickle

from second import ll  # isort: skip
from gmpy2 import mpq
from linear import groups
from localpoints import d, e
from localpts import co, params
from sage.all import QuadraticField

for m in groups:
    l = groups[m]["l"]
    K = QuadraticField([d, e][l], "r")
    for i in range(4):
        den, dd, ff, sc = params(l, m, i)
        lam = ll.lam(l, i, K.gen()) * int(co[str(m)]["ratio"][i])

        def py(x):
            return mpq(str(x))

        rows = [
            (int(u), tuple(map(py, [a, b])), tuple(map(py, [c, h])))
            for u, a, b, c, h in ff
        ]
        c = K(den) / lam
        for x, y in sc:
            c /= x + y * K.gen()
        pickle.dump((tuple(map(py, c.list())), rows), open(f"g{m}-{i}.pkl", "wb"))
