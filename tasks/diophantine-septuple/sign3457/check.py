"""Verify the linear functionals, both bases, and their unique common twist."""

import json, pickle
from pathlib import Path
from second import Sub, g2, ll, rsqrt, wt  # isort: skip
from prepoints import ref, valc, sol
from cases import KEYS
from recover import pack, local_class, parity, kummer, vector, rank, bits
from math import prod

ll.install()


def restricted(p, m, b):
    _, _, r, data = pickle.load(open(f"pt{p}-{m}-{b}-2.pkl", "rb"))
    D, M = data[3:5]
    out = []
    for i in range(4):
        g = g2(m, i, p, r, data, alternate=True)
        c = valc(m, i, r, M) * ref(m, i, r)
        if p == 2:
            v = Sub(g, D) / c
            b0 = rsqrt(v.v, D)
            b1 = rsqrt([t * 2 for t in v.v], D)
            assert (b0 is None) != (b1 is None)
            out.append(int(b0 is None))
        else:
            assert len(D) == 2 and not D[1].valuation() % 2
            v = wt.oddclass(c.v, D) ^ g
            assert not v & 1
            out.append(v >> 1)
    return out


# Check kernels of restriction on the base (-1,2,5).
for m, kernel in [(38, [0, 3, 5, 6]), (47, [0, 1, 4, 5])]:
    _, _, r, data = pickle.load(open(f"pt2-{m}-0-2.pkl", "rb"))
    D = data[3][:2] if m == 38 else data[3]
    assert [
        s
        for s in range(8)
        if rsqrt(
            [D[0] * prod(x for i, x in enumerate([-1, 2, 5]) if s >> i & 1)]
            + [D[0] * 0] * (len(D) - 1),
            D,
        )
    ] == kernel
    print("Dyadic restriction kernel", m, kernel)

# Store a linear functional and its value in each coordinate of a local tuple.
obs = {}


def observe(p, i, mask, v):
    assert (p, i, mask) not in obs
    obs[p, i, mask] = v


for m, i, t in KEYS:
    result = json.loads(Path(f"answer{m}-{i}-{t}.json").read_text())
    for pp, x in result.items():
        p = int(pp)
        if p == 2:
            observe(2, i, 7, x)
        else:
            observe(p, i, 1, x & 1)
            observe(p, i, 2, x >> 1)
for p, m in [(2, 47), (383, 38), (23, 43)]:
    vals = restricted(p, m, 0)
    print("Direct valuation bits", p, vals)
    for i, x in enumerate(vals):
        if (p, i, 2) in obs:
            assert obs[p, i, 2] == x
        else:
            observe(p, i, 2, x)


def evaluate(p, a):
    res = 0
    for j in range(4):
        l = (a >> (bits(p) * j)) % 2 ** bits(p)
        if not l:
            continue
        if p == 2:
            assert l in (2, 5, 7)
            if l & 1:
                res ^= obs[p, j, 7]
            if l in (2, 5):
                res ^= obs[p, j, 2]
        else:
            for h in (1, 2):
                if l & h:
                    res ^= obs[p, j, h]
    return res


def response(p, a):
    assert all(not parity(a & vector(p, w)) for w in kummer(p))
    return pack(
        parity(a & vector(p, [local_class(p, int(x)) for x in v]))
        for v in sol["twists"]
    )


def solve(pairs):
    equations = []
    for p, a in pairs:
        u = response(p, a)
        b = evaluate(p, a)
        print("Equation", p, a, u, b)
        equations.append((u, b))
    assert rank([u for u, _ in equations]) == 8
    Z = [z for z in range(256) if all(parity(z & u) == b for u, b in equations)]
    assert len(Z) == 1
    return Z[0]


extra = [(2, 1029), (2, 1400)]
first = extra + [
    (13, 65),
    (113, 193),
    (106207, 19),
    (26339, 67),
    (383, 132),
    (1777, 16),
]
second = extra + [(p, a) for p, a, u in sol["tests"][2:]]
z = solve(first)
assert z == solve(second)
old = []
for p, a, u in sol["tests"]:
    assert u == response(p, a)
    b = parity(z & u)
    if p != 2:
        assert evaluate(p, a) == b
    old.append(b)
assert old == [0, 1, 0, 0, 0, 1, 0, 0] and z == 87
print("Reference bits", old)
print("Unique twist", z)
