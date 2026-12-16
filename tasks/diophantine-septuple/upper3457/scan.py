"""Find completely split branches and local valuations of the upper radicands."""

from classes import load, root, bit, remove, S, D, square, mpz
from batch import labels
from pathlib import Path
import json
from functools import lru_cache


def tables(v):
    x = [mpz(1)]
    for t in v:
        x.extend([h * t for h in x])
    return x


def fw(v):
    v = list(v)
    for h in (1, 2, 4, 8):
        for i in range(16):
            if not i & h:
                v[i], v[i ^ h] = v[i] + v[i ^ h], v[i] - v[i ^ h]
    return v


def rootsq(x, p, n):
    if not x:
        raise ArithmeticError("precision")
    a, v = remove(x, p)
    if v >= n - 5:
        raise ArithmeticError("precision")
    if v % 2 or not square(a, p):
        return None
    return root(a, p, n - v) * mpz(p) ** (v // 2)


@lru_cache(None)
def r0(l, p, n):
    return root(mpz(D[l]), p, n)


def rows(l, m, p, s, model, n):
    a, g, tw = model
    z = r0(l, p, n) * s
    M = mpz(p) ** n
    rs = []
    for x, y in a:
        v = rootsq((x + y * z) % M, p, n)
        if v is None:
            return []
        rs.append(v)
    t = [h % M for h in tables(rs)]
    cols = [
        fw([((c[2 * j] + c[2 * j + 1] * z) * x) % M for j, x in enumerate(t)])
        for c in g
    ]
    out = []
    for sign in range(16):
        for k, r in [(0, [1] * 4), (16, tw)]:
            a0 = [(c[sign] * x) % M for c, x in zip(cols, r)]
            if any(not x or remove(x, p)[1] >= n - 7 for x in a0):
                raise ArithmeticError("precision")
            if all(not bit(x, p) for x in a0):
                out.append(
                    (
                        k,
                        sign,
                        [z] + [-x if sign >> j & 1 else x for j, x in enumerate(rs)],
                        a0,
                    )
                )
    return out


def all_splits():
    active = S
    cover = {p: [] for p in active}
    for l, m in labels():
        model = load(l, m)
        for p in active:
            if not square(D[l], p):
                continue
            for s in (1, -1):
                for n in [60 if p > 13 else 240, 900, 4096, 16000]:
                    try:
                        a = rows(l, m, p, s, model, n)
                        break
                    except ArithmeticError:
                        pass
                else:
                    raise ArithmeticError((p, l, m, s))
                for k, sign, z, g in a:
                    cost = sum(int(remove(x, p)[1]) for x in z + g)
                    cover[p].append((l, m, k, n, s, sign, cost))
    return cover


if __name__ == "__main__":
    c = all_splits()
    Path("places.json").write_text(json.dumps(c))
    for p, a in c.items():
        print(p, len(a), min(a, key=lambda x: x[-1]) if a else "-")
