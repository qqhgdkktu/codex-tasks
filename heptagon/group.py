"""Independent group-law check of the four-point control. SageMath 10.10."""
from itertools import combinations as choose, combinations_with_replacement, product
from sage.all import QQ, EllipticCurve, prod
from controls import Q, bank, check, interpolate


def check_row(t):
    (x, y), = [(z, w) for z, w in choose(t, 2) if not (1+z*w).is_square()]
    good = tuple(e for e in t if e not in (x, y))
    counts = [0, 0, 0]
    for a, b, c in choose(good, 3):
        h = a*b*c
        E = EllipticCurve(QQ, [0, a*b+a*c+b*c, 0, h*(a+b+c), h*h])
        args = (QQ(0),) + tuple(e for e in good if e not in (a, b, c)) + (x, y)
        points = []
        for z in args:
            v = prod(1+z*k for k in (a, b, c))
            check(v.is_square() and v != 0)
            points.append(E(h*z, h*abs(v.sqrt())))
        P = {s*(i+1): s*p for i, p in enumerate(points) for s in (-1, 1)}
        sums = {(i, j): P[i]+P[j] for i in P for j in P if abs(i) <= abs(j) and i != -j}
        hits = []
        for indices in combinations_with_replacement(range(1, 6), 4):
            if indices[-1] < 4:
                continue
            keys = sorted(set(indices))
            for signs in product((-1, 1), repeat=len(keys)-1):
                choice = dict(zip(keys, (1,)+signs))
                i, j, k, l = [choice[z]*z for z in indices]
                if sums[i, j] == sums[-k, -l]:
                    hits.append((i, j, k, l))
                    counts[0] += 1
                    counts[1] += int(len(keys) < 4)
                    counts[2] += int(4 in keys and 5 in keys)
        # Compare solutions on this curve, including multiplicities and signs.
        base_q = tuple(Q(str(e)) for e in (a, b, c))
        args_q = tuple(Q(str(e)) for e in args)
        check(sorted(hits) == sorted(interpolate(base_q, args_q)), base_q)
    return counts


if __name__ == "__main__":
    total = [0, 0, 0]
    miss, one = [], []
    rows = 0
    for row in bank(1):
        rows += 1
        nums = tuple(QQ(a) for a in row["entries_sorted"].split())
        n = check_row(nums)
        total = [a+b for a, b in zip(total, n)]
        if not n[0]:
            miss.append(row["id"])
        if not n[2]:
            one.append(row["id"])
    print("Group law: total, repeated, both", total)
    check(rows == 92)
    print("Signed solutions match interpolation separately on all", rows*10, "curves.")
    print("No relation", miss)
    print("None through both", one)
    check(total == [450, 87, 204] and miss == ["AS086"])
    check(one == ["AS013", "AS024", "AS031", "AS044", "AS062", "AS086"])
