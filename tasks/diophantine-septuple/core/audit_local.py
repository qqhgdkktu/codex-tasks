"""Alternative QF_LRA and terminal-case replay. Pass cells.jsonl to Python with Z3.

The variable for each ray is positive, without fixing any scale.
All triangle constraints include the auxiliary zero. Impose the four-residue
rule and the cancellation rule for equal square orders without any prescreening.
The analytic contradictions for the named terminal patterns are in the paper.
"""

import json
import sys
from collections import Counter
from itertools import combinations as cb
from itertools import permutations as pm
from itertools import product

from z3 import And, Implies, Or, Real, SolverFor, sat, unsat

W = frozenset(range(7))
J = W | {7}


def solve(E, R, rays):
    # All pair constraints at once. No scaling chosen.
    constraints = []

    def add(*a):
        constraints.extend(a)

    def min2(x, y, z):
        # None of the three orders is the unique minimum.
        add(Or(y <= x, z <= x), Or(z <= y, x <= y), Or(x <= z, y <= z))

    def unique(x, y, z):  # z = min(x,y) unless equal, when strictly greater
        add(Or(And(x == y, z > x), And(x < y, z == x), And(x > y, z == y)))

    t = [Real("s" + str(i)) for i in range(len(rays))]
    for b in t:
        add(b > 0)
    w = [sum(r[i] * a for a, r in zip(t, rays)) for i in range(7)]
    D, T = {}, {}
    for a, b in cb(range(8), 2):
        if b == 7:
            h, order = w[a], 0
        else:
            h = Real("d" + str(a) + str(b))
            order = Real("u" + str(a) + str(b))
            add(Implies(And(w[a] < 0, w[a] == w[b]), h > w[a]))
            unique(0, w[a] + w[b], order)
        D[a, b] = D[b, a] = h
        T[a, b] = T[b, a] = order
    # The origin (7) enforces the direct relation between D and w.
    for a, b, c in cb(J, 3):
        min2(D[a, b], D[b, c], D[c, a])
    # Leading residues of nonzero squares agree, hence a strict inequality on ties.
    for i in W:
        for j, k in cb(W - {i}, 2):
            unique(T[i, j], T[i, k], w[i] + D[j, k])
    # Translating any four entries cannot give four distinct residues.
    for q in cb(W, 4):
        add(Or(*(D[i, j] != 0 for i, j in cb(q, 2))))
    packs = [W - set(e) for e in E] + [J - set(r) for r in R]
    for q in packs:
        if 7 in q:
            for a, b, c, d in pm(q - {7}):
                if a < min(b, c, d):
                    min2(2 * D[a, c], 2 * D[b, d], T[a, b] + T[c, d])
    for A, B in cb(packs, 2):
        q = A & B
        if len(q) != 4:
            continue
        x, y = A ^ B
        if 7 in q:
            k = 0
        else:
            k = Real("k" + str(x) + str(y) + "".join(map(str, sorted(q))))
            min2(sum(w[a] for a in q), 0, k)
        add(sum(T[a, b] for a, b in cb(q, 2)) == 4 * k + 2 * D[x, y])
        for a, b, c, d in pm(q):
            if a == 7:
                continue
            if a < min(b, c, d) and c < d:
                p, r = T[a, b], T[c, d]
                add(Implies(And(p > 0, r > 0), And(k <= p, k <= r, Or(k == p, k == r))))
            if b < c:
                min2(
                    2 * (T[a, b] + T[a, c]),
                    2 * (w[a] + D[a, d] + T[b, c]),
                    2 * k + T[a, x] + T[a, y],
                )
    sol = SolverFor("QF_LRA")
    sol.add(*constraints)
    ans = sol.check()
    assert ans in [sat, unsat]
    return ans == sat


def check_sep(P, S):
    pairs = [s & P for s in S if len(s & P) == 2]
    reach = {min(P)}
    for t in range(4):
        for p in pairs:
            if reach & p:
                reach |= p
    assert reach == P
    for R in product(range(3), repeat=7):
        if R[min(P)] != 0 or any(len({R[i] for i in p}) < 2 for p in pairs):
            continue
        for H in [1, 0]:
            possible = True
            for s in S:
                k = s & P
                r = s - P
                if (
                    len(k) == 3
                    and (sum(R[i] for i in r) + 1 - H * sum(R[i] for i in k)) % 3
                ):
                    possible = False
                if len(k) == 4 and (len(r) == 0 or (0 in [R[i] for i in r]) == bool(H)):
                    possible = False
            assert not possible


def classify(E, R, rays):
    U = [W - set(t) for t in E + R]
    m = tuple(map(sum, zip(*rays)))
    P = {i for i in W if m[i] < 0}
    sep = (
        len(P) == 4
        and all(
            all(x[i] == x[j] for i, j in cb(P, 2))
            and all(x[i] + x[j] >= 0 for i in P for j in W - P)
            for x in rays
        )
        and all(m[i] + m[j] > 0 for i in P for j in W - P)
    )
    if sep and all(any(t & P == set(p) for t in U) for p in cb(P, 2)):
        return "six_pairs"
    if not solve(E, R, rays):
        return "linear"
    if sep:
        check_sep(P, U)
        return "four_separated"
    assert len(rays) == 1
    for p in pm(P):
        for q in pm(W - P):
            v = tuple(m[x] for x in p + q)
            if v == (-1, -1, -1, -1, 1, 1, 2):
                a, b, c, d, x, y, z = p + q
                if all(
                    t in U
                    for t in [
                        {a, b, c, z},
                        {a, b, x, y},
                        {a, b, y, z},
                        {a, d, x, z},
                        {b, d, x, z},
                        {c, d, y, z},
                    ]
                ):
                    return "four_mixed"
            if v == (-2, -2, -2, 0, 2, 2, 3):
                a, b, c, u, x, y, z = p + q
                if all(
                    t in U
                    for t in [
                        {a, b, x, z},
                        {a, c, y, z},
                        {b, c, u, x},
                        {a, c, u, x, z},
                        {b, c, x, y, z},
                    ]
                ):
                    if {a, b, u, y} in U and {b, c, u, y, z} in U:
                        return "three_B"
                    if {a, c, u, y} in U and {b, c, u, y, z} in U:
                        return "three_C"
                    if {a, c, u, y} in U and {a, b, u, y, z} in U:
                        return "three_alt"
    raise ValueError([E, R, rays])


def main(path):
    if not __debug__:
        raise SystemExit("Run without -O")
    counts = Counter()
    with open(path) as f:
        for m, _, E, R, A in map(json.loads, f):
            counts[m, classify(E, R, A)] += 1
    print(sorted(counts.items()))
    assert counts == {
        (5, "six_pairs"): 26,
        (5, "linear"): 20,
        (6, "six_pairs"): 122,
        (6, "linear"): 457,
        (6, "four_separated"): 13,
        (6, "four_mixed"): 1,
        (6, "three_B"): 12,
        (6, "three_C"): 1,
        (6, "three_alt"): 1,
    }


if __name__ == "__main__":
    main(sys.argv[1])
