"""Exact Kummer class changes under all four middle sign generators."""

from norm import field
from classes import dct
from mq import scale, mpz
from batch import labels
from math import prod
from concurrent.futures import ProcessPoolExecutor
import argparse


def check(l, m):
    T, G = field(l, m, 0)
    for j in range(4):
        t = 15 ^ (1 << j)
        for i, col in enumerate(G):
            a = prod(
                int(r["coords"][i])
                for k, r in enumerate(dct["basis"][:4])
                if t >> k & 1
            )
            y = [-q if k & (2 << j) else q for k, q in enumerate(col)]
            z = scale(T.mul(col, y), mpz(a))
            W = T.sqrt(z)
            assert W, (l, m, i, j)
            u, d = W
            assert T.sq(u) == scale(z, d * d)
    return l, m, 16


def task(z):
    return check(*z)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    n = parser.parse_args().workers
    if n == 1:
        for t in labels():
            print(*task(t), flush=True)
    else:
        with ProcessPoolExecutor(n) as pool:
            for t in pool.map(task, labels()):
                print(*t, flush=True)
