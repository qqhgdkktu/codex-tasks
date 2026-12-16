"""Multiply by the first projector coefficient to remove the remaining gamma radical."""

import pickle
import sys

import normsign as n
from normsign import O, mul, neg, poly, qnorm


def adjust(m, i, t):
    n.setup(m, i)
    rows, known, abc, eta = pickle.load(open(f"n{m}-{i}-{t}.pkl", "rb"))
    c, ff = pickle.load(open(f"g{m}-{i}.pkl", "rb"))
    c = mul(c, mul(n.R[1 << i], n.R[15]))

    def eat(u, x):
        rows[u] = poly(rows.get(u, {0: O}), x)

    eat(1 << i, {1 << i: O})
    for N, a, b in ff:
        u = N << 4
        y = {0: a, u: neg(b)}
        eat(u, y)
        if N.bit_count() >= 3:
            c = mul(c, qnorm(y))
    eat(0, {0: c})
    pickle.dump((rows, known, abc, eta), open(f"a{m}-{i}-{t}.pkl", "wb"))


if __name__ == "__main__":
    adjust(*map(int, sys.argv[1:4]))
