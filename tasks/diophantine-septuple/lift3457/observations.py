"""Reconstruct the extra vertical or point records in a temporary directory.
The two stages use separate interpreters because installing the shifted
model changes the first four radical coefficients in localpoints.
"""

from paths import DATA, load, ROOT
from collections import defaultdict
import sys
from common import get, baseval, layout, adjs
from good import good, old

sys.path.insert(0, str(ROOT / "global3457/local"))


def add(p, m, b, I):
    h = [0] * 4
    g = good(p, m, b, I, h, 65)
    K, r, A, z = get(m, p, b)
    R, J, ids, sc = layout(p, A)
    mu = adjs(m, p, r, R, ids, sc)
    return [
        p,
        m,
        b,
        "vertical",
        h,
        g,
        mu,
        [(a >> 1) ^ v for a, v in zip(mu, g)],
        [],
        None,
        [],
    ]


def local(p, req, high):
    from second import solvepoint, pointdata, g2

    pts, _, vals = solvepoint(p, req, high)
    for pt, row in zip(pts, vals):
        for m, v in row.items():
            data = pointdata(p, pt, m, v)
            b, mask, idx, D = data[:4]
            assert (m, b, idx) in req
            g = [g2(m, i, p, pt[1], data, alternate=high) for i in range(4)]
            from localpts import rad

            r = pt[1]
            A = rad(pt[0], m, r)[:4]
            R, J, ids, sc = layout(p, A, mask)
            assert list(J) == list(idx), (p, J, idx)
            mu = adjs(m, p, r, R, ids, sc)
            w = [u ^ v for u, v in zip(mu, g)]
            yield [
                p,
                m,
                b,
                "comparison",
                [],
                g,
                mu,
                w,
                [],
                mask,
                [baseval(p, R[1])] if idx else [],
            ]


def main():
    mode, high = sys.argv[1:3]
    target = {tuple(r[:3]): r for r in load(DATA / "extra.json")}
    todo = defaultdict(list)
    for p, m, b, I in load(DATA / "branches.json"):
        if (mode == "vertical") == (p in old or p not in S):
            continue
        todo[p].append((m, b, I))
    if mode == "point":
        from second import ll

        ll.install()
    count = 0
    for p, req in todo.items():
        cmd = local(p, req, int(high)) if mode == "point" else [add(p, *r) for r in req]
        for x in cmd:
            k = tuple(x[:3])
            assert x == target.pop(k), k
            count += 1
        if count % 100 < len(req):
            print(mode, count, flush=True)
    assert count == (97 if mode == "vertical" else 1434)
    print(mode, "verified", count, "rows")


if __name__ == "__main__":
    from plan import S

    main()
