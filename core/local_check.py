"""Exact linear tests on open cones, followed by terminal case matching.

Run python local_check.py cells.jsonl [--cvc5].  The two back ends solve the
same relaxation over the reals. Each satisfiable cell must be covered by
one of the explicit final contradictions in the paper.
"""

import json
import sys
from collections import Counter
from itertools import combinations as cb
from itertools import permutations, product

if "--cvc5" in sys.argv:
    from cvc5.pythonic import (
        And,
        If,
        Implies,
        Or,
        Real,
        Reals,
        RealVal,
        Solver,
        sat,
        simplify,
        unsat,
    )
else:
    from z3 import (
        And,
        If,
        Implies,
        Or,
        Real,
        Reals,
        RealVal,
        Solver,
        sat,
        simplify,
        unsat,
    )

I = range(7)


def mn(a, b):
    return If(a < b, a, b)


def twice(a, b, c):
    return Or(And(a == b, a <= c), And(b == c, b <= a), And(c == a, c <= b))


def run(E, R, rays):
    # Label 7 represents the auxiliary entry zero, never part of the tuple.
    J = set(range(8))
    Qs = [J - e - {7} for e in E] + [J - r for r in R]
    mid = tuple(map(sum, zip(*rays)))
    ps = {i for i in I if mid[i] < 0}
    s = Solver()
    t = Reals(" ".join("t" + str(i) for i in range(len(rays))))
    for x in t:
        s.add(x > 0)
    w = [simplify(sum(a * r[i] for a, r in zip(t, rays))) for i in I]
    s.add(sum(t) == 1)
    D = {}
    T = {}

    def eq(i, j):
        return all(r[i] == r[j] for r in rays)

    def fixed(i, j):
        return all(r[i] <= r[j] for r in rays) or all(r[i] >= r[j] for r in rays)

    # T is the order of 1+x_i x_j, D that of x_i-x_j.
    for i, j in cb(range(8), 2):
        if j == 7:
            D[i, j] = D[j, i] = w[i]
            T[i, j] = T[j, i] = RealVal(0)
            continue
        if mid[i] + mid[j] == 0:
            assert all(r[i] + r[j] == 0 for r in rays)
            l = Real(f"T{i}{j}")
            s.add(l > 0)
        else:
            assert all((r[i] + r[j]) * (mid[i] + mid[j]) >= 0 for r in rays)
            l = w[i] + w[j] if mid[i] + mid[j] < 0 else RealVal(0)
        T[i, j] = T[j, i] = l
        if fixed(i, j) and not eq(i, j):
            h = w[i] if mid[i] < mid[j] else w[j]
        else:
            h = Real(f"D{i}{j}")
            if eq(i, j):
                s.add(h > w[i] if i in ps else h >= w[i])
            else:
                s.add(If(w[i] == w[j], h >= w[i], h == mn(w[i], w[j])))
        D[i, j] = D[j, i] = h
    for a, b, c in cb(I, 3):
        s.add(twice(D[a, b], D[b, c], D[c, a]))
    for a in I:
        for b, c in cb([k for k in I if k != a], 2):
            if mid[a] + mid[b] != 0 and mid[a] + mid[c] != 0:
                continue
            l, r = T[a, b], T[a, c]
            u = w[a] + D[b, c]
            s.add(If(l == r, u > l, u == mn(l, r)))
    # Double fifths: discriminant, mixed matching and evaluation.
    for k, (A, B) in enumerate(cb(Qs, 2)):
        if len(A & B) != 4:
            continue
        Q = sorted(A & B)
        x, y = sorted(A ^ B)
        if 7 in Q:
            z = RealVal(0)
        else:
            r = sum(w[j] for j in Q)
            z = Real("k" + str(k))
            s.add(If(r == 0, z >= 0, z == mn(0, r)))
        s.add(2 * D[x, y] + 4 * z == sum(T[a, b] for a, b in cb(Q, 2)))
        a = Q[0]
        for b in Q[1:]:
            c, d = [j for j in Q if j not in (a, b)]
            s.add(Implies(And(T[a, b] > 0, T[c, d] > 0), z == mn(T[a, b], T[c, d])))
        for a in Q:
            if a == 7:
                continue
            for d in Q:
                if a == d:
                    continue
                b, c = [j for j in Q if j not in (a, d)]
                s.add(
                    twice(
                        2 * (T[a, b] + T[a, c]),
                        2 * (w[a] + D[a, d] + T[b, c]),
                        2 * z + T[a, x] + T[a, y],
                    )
                )
    # Direct R4 identity, both difference pairings.
    for Q in Qs:
        if 7 in Q:
            H = sorted(Q - {7})
            for a, b in cb(H, 2):
                c, d = sorted(set(H) - {a, b})
                s.add(twice(2 * D[a, c], 2 * D[b, d], T[a, b] + T[c, d]))
                s.add(twice(2 * D[a, d], 2 * D[b, c], T[a, b] + T[c, d]))
    # Four elements with all six differences of order zero would reduce
    # after translation to four distinct elements of F_3.
    for q in cb(ps, 4):
        s.add(Or(*[D[a, b] != 0 for a, b in cb(q, 2)]))
    chk = s.check()
    if chk == unsat:
        return False
    if chk == sat:
        return True
    raise ArithmeticError("Unknown solver result")


def res4(P, sets):
    V = set(range(7))
    A = sorted(P)
    N = sorted(V - P)
    exact = {tuple(sorted(q & P)) for q in sets if len(q & P) == 2}
    # graph connectivity guarantees integral differences wrt first
    K = {A[0]}
    for i in range(3):
        for u, v in exact:
            if u in K or v in K:
                K.update([u, v])
    if K != P:
        return ["disconnect"]
    sets3 = [(q & P, q - P) for q in sets if len(q & P) == 3]
    sets4 = [q - P for q in sets if len(q & P) == 4]
    sol = []
    for seq in product(range(3), repeat=3):
        r = dict(zip(A, (0,) + seq))
        if any(r[i] == r[j] for i, j in exact):
            continue
        for h in (0, 1):
            for xy in product(range(3), repeat=3):
                X = dict(zip(N, xy))
                if any(
                    (sum(X[i] for i in J) + 1 - h * sum(r[i] for i in B)) % 3
                    for B, J in sets3
                ):
                    continue
                if any(not J or any(bool(X[j]) != bool(h) for j in J) for J in sets4):
                    continue
                sol.append((seq, h, xy))
    return sol


def match(rays, sets, names, orders, required):
    # Equalities on *all* rays, with a strictly positive common scale.
    if len(rays) != 1:
        return False
    r = rays[0]
    if sorted(r) != sorted(orders):
        return False
    for perm in permutations(I):
        if tuple(r[i] for i in perm) != orders:
            continue
        t = dict(zip(names, perm))
        if all({t[j] for j in q} in sets for q in required.split()):
            return True
    return False


def classify(E, R, rays):
    mid = tuple(map(sum, zip(*rays)))
    P = {i for i in I if mid[i] < 0}
    sets = [set(I) - e for e in E + R]
    separated = (
        len(P) == 4
        and min(mid[i] for i in set(I) - P) > -min(mid)
        and all(
            len({r[i] for i in P}) == 1 and min(r[i] for i in set(I) - P) >= -min(r)
            for r in rays
        )
    )
    if separated and len({frozenset(P & q) for q in sets if len(P & q) == 2}) == 6:
        return "six_pairs"
    if not run(E, R, rays):
        return "linear"
    if separated and not res4(P, sets):
        return "four_separated"
    if match(
        rays,
        sets,
        "ABCDxyz",
        (-1, -1, -1, -1, 1, 1, 2),
        "ABCz ABxy AByz ADxz BDxz CDyz",
    ):
        return "four_mixed"
    for tag, pair in [
        ("three_B", "ABUy BCUyz"),
        ("three_C", "ACUy BCUyz"),
        ("three_alt", "ACUy ABUyz"),
    ]:
        if match(
            rays,
            sets,
            "ABCUxyz",
            (-2, -2, -2, 0, 2, 2, 3),
            "ABxz ACyz BCUx ACUxz BCxyz " + pair,
        ):
            return tag
    raise ArithmeticError(("uncovered cell", E, R, rays))


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    counts = Counter()
    with open(sys.argv[1]) as f:
        for i, line in enumerate(f):
            m, _k, E, R, A = json.loads(line)
            counts[m, classify(list(map(set, E)), list(map(set, R)), A)] += 1
    print(sorted(counts.items()))
    assert sum(counts.values()) == 653
    assert sum(v for (m, t), v in counts.items() if t == "linear") == 477
    print("All 653 cells covered.")


if __name__ == "__main__":
    main()
