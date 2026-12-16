from local_check import local, spots
from place import chart, prep, row
from batch import labels
from classes import load
import sys


def one(l, m):
    a, Y, Z = chart(l, m)
    A, G, T = load(l, m)
    assert all(list(v.list()) == list(t) for v, t in zip(a, A)) and T == list(
        row(16)[:4]
    )
    p, h, rt = next(spots(l, m))
    n = 0
    K, F, r, s, B, H = prep(l)
    assert all(g for g in G)
    for i in range(4):
        g = [F(int(x)) + r * int(y) for x, y in zip(G[i][::2], G[i][1::2])]
        for j in [0, 1, 2, 4, 8]:
            v = local(l, m, i, g, p, h, rt, flip=j)
            if l and j == 0:
                assert local(l, m, i, g, p, h, rt, flip=j, cs=-1) == v
            n += 1 + int(l != 0 and j == 0)
    return p, n


if __name__ == "__main__":
    for l, m in labels()[int(sys.argv[1]) :: int(sys.argv[2])]:
        p, n = one(l, m)
        print(l, m, p, n, flush=True)
