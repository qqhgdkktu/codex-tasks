"""Combine two subfield factors on the marked degree-one branches only."""

from collections import defaultdict

from local import d, evals, hens, json, mono, out, rad, read, sys, val
from spectrum import Counter, spectrum


def values(br, v, good):
    a0 = [0] * 8
    a1 = [0] * 8
    for w in range(4):
        keys = [w + 4 * i for i in range(4)]
        u = [v[j] % 2 for j in keys]
        if sum(u) % 2:
            j = next(s for s in keys if s in good)
            u[j // 4] ^= 1
        assert sum(u) % 2 == 0
        # Order rows by sign of sqrt(a2) and columns by sign of sqrt(a3).
        a0[w] = u[0]
        a0[w + 4] = u[1]
        a1[w] = 0
        a1[w + 4] = u[0] ^ u[2]
        assert all(
            (a0[w + (i & 4)] ^ a1[w + ((i >> 1) & 4)]) == u[i // 4] for i in keys
        )
    return a0, a1


def transform(br, h, values):
    p, r, *rs = br
    m = p * p
    r = hens(d, r, m)
    rs = [hens(x + y * r, u, m) for u, (x, y) in zip(rs, rad)]
    terms = mono([rs[0], rs[1], rs[h]], m)
    y = [p if v else 1 for v in values]
    f = [
        sum((-v if (s & i).bit_count() % 2 else v) for s, v in enumerate(y))
        * pow(8 * t, -1, m)
        % m
        for i, t in enumerate(terms)
    ]
    return r, f


def interpolate(p, orders):
    m = p * p
    if len(orders) == 1:
        orders = orders + [((-orders[0][0]) % m, [1] + [0] * 7)]
    (r, f), (u, g) = orders
    assert (r + u) % m == 0
    z = [(0, 0)] * 8
    for j, (x, y) in enumerate(zip(f, g)):
        v = (x - y) * pow(r - u, -1, m) % m
        idx = (j & 4) | ((j & 1) << 1) | ((j & 2) >> 1)
        z[idx] = ((x - v * r) % m, v)
    return z


def chinese(data):
    q = 1
    z = [(0, 0)] * 8
    for p, items in sorted(data.items()):
        h = interpolate(p, items)
        m = p * p
        a = pow(q, -1, m)
        z = [
            tuple(x + q * ((y - x) * a % m) for x, y in zip(old, new))
            for old, new in zip(z, h)
        ]
        q *= m
    return [[str(x if 2 * x <= q else x - q) for x in pair] for pair in z]


def compute():
    byp = {h: defaultdict(list) for h in (2, 3)}
    for br, orders, good in spectrum():
        rows = values(br, orders[1], good)
        assert rows == values(br, orders[-1], good)
        for h, row in zip((2, 3), rows):
            byp[h][br[0]].append(transform(br, h, row))
    return {str(h): chinese(items) for h, items in byp.items()}


def check(data):
    assert set(data) == {"2", "3"}
    z = {int(h): [int(x) for v in g for x in v] for h, g in data.items()}
    counters = Counter()
    for br, orders, good in spectrum():
        p, r, *rs = br
        m = p * p
        r = hens(d, r, m)
        rs = [hens(x + y * r, u, m) for u, (x, y) in zip(rs, rad)]
        mult = {h: evals(col, r, [rs[1], rs[0], rs[h]], m) for h, col in z.items()}
        assert all(x in [p, 1] for vv in mult.values() for x in vv)
        for e, v in orders.items():
            for s in range(16):
                w = (s >> 1 & 1) + 2 * (s & 1)
                j = v[s]
                for h in (2, 3):
                    j += val(mult[h][w + 4 * (s >> h & 1)], p)
                counters["tested", e] += 1
                if j % 2:
                    assert s in good, (br, e, s)
                    counters["remaining odd and split", e] += 1
    for e in [1, -1]:
        assert (
            counters["tested", e] == 2544
            and counters["remaining odd and split", e] == 179
        )
    print(counters)


if __name__ == "__main__":
    dest = out / "local-factors.json"
    if "--build" in sys.argv:
        data = compute()
        text = json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n"
        if dest.exists():
            assert dest.read_text() == text
        else:
            dest.write_text(text)
    check(read(dest))
