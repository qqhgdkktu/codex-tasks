"""Finite disjointness checks for restricting to a single upper label per field."""

from classes import D, dct, legendre
import itertools, json
from gmpy2 import is_prime
from batch import HERE


def pivots(V):
    tab = {}
    for x in V:
        while x:
            t = x.bit_length() - 1
            if t not in tab:
                tab[t] = x
                break
            x ^= tab[t]
    return len(tab)


def run():
    ids = json.loads((HERE / "selection.json").read_text())["fields"]
    assert len(set((a, b) for a, b, c in ids)) == len(ids) == 13
    masks = {0: 64, 9: 70, 13: 73, 16: 75, 25: 79}
    coord = [list(map(int, t["coords"][:4])) for t in dct["basis"]]
    base = list(D.values()) + sum(coord, [])
    pr = [p for p in range(3, 2400, 2) if is_prime(p) and all(t % p for t in base)]

    def bits(t):
        return sum(int(legendre(t, p) < 0) << i for i, p in enumerate(pr))

    A = [bits(d) for d in D.values()]
    M = [[0] * 4]
    for v in coord:
        M += [[x ^ bits(y) for x, y in zip(r, v)] for r in M]
    H = {l: [] for l in D}
    for l, m, k in ids:
        H[l] += [m, m ^ masks[l]]

    def compatible(t, u):
        return pivots(A + M[t] + M[u]) == 13

    R = list(range(1, 32)) + list(range(64, 96))
    assert pivots(A) == 5 and all(pivots(A + M[t]) == 9 for t in R)
    done = {1}
    while len(done) < 15:
        old = done.copy()
        for u in range(1, 16):
            if u in done:
                continue
            if any(compatible(t, u) for t in old):
                done.add(u)
        print("upper labels", sorted(done))
        assert old != done
    low = min(sum(compatible(h, t) for h in range(1, 16)) for t in R)
    assert low > 0 and len(pr) == 315
    print("cross-label choices", low)
    for l in H:
        assert len(H[l]) >= 2
        a, b = next(
            (x, y)
            for x, y in itertools.combinations(H[l], 2)
            if all(compatible(x ^ y, x ^ t) for t in H[l] if t not in [x, y])
        )
        print("base, labels with conjugates, pivot", l, len(H[l]), a, b)


if __name__ == "__main__":
    run()
