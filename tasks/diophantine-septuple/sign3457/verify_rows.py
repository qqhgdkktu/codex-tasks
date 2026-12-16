"""Standard Python check of the stored trace ledger, twist responses and Lean rows."""

import ast
import json
from pathlib import Path
from cases import CASES, KEYS, requests

if not __debug__:
    raise SystemExit("Enable assertions.")
here = Path(__file__).resolve().parent
candidates = json.loads((here.parent / "lift3457/data/candidates.json").read_text())
lean = (here / "Orbit.lean").read_text()
log = (here / "replay.log").read_text().splitlines()


def local(p, x):
    val = 0
    while not x % p:
        val ^= 1
        x //= p
    if p == 2:
        return 2 * val + {1: 0, 3: 5, 5: 4, 7: 1}[x % 8]
    return 2 * val + int(pow(x, (p - 1) // 2, p) != 1)


def dot(m, u):
    return (m & u).bit_count() % 2


def response(p, a):
    def packed(xs):
        return sum(
            local(p, int(x)) << ((3 if p == 2 else 2) * j) for j, x in enumerate(xs)
        )

    return sum(dot(packed(xs), a) << j for j, xs in enumerate(candidates["twists"]))


def solve(rows):
    return [z for z in range(256) if all(dot(z, a) == b for a, b in rows)]


def inspect(lines):
    assert [int(r.split()[1]) for r in lines if r.startswith("Point ")] == sorted(
        requests()
    )
    data = iter(lines[len(KEYS) + len(requests()) :])
    obs = {}
    for m, i, t in KEYS:
        line = next(data).split()
        assert line[0] == "Coefficient" and tuple(map(int, line[1:4])) == (m, i, t)
        _, refs, targets = CASES[m, t]
        choices = []
        for p, b, n, c in refs:
            line = next(data).split()
            assert line[:3] == ["calibrate", str(p), str(n)]
            x, L, R = map(int, line[3:])
            assert L ^ R == 1
            choices.append([L, R].index(x))
        assert len(set(choices)) == 1
        for p, b, js in targets:
            if i not in js:
                continue
            u = next(data).split()
            assert u[:5] == ["test", str(p), "branch", str(b), "classes"]
            L, R = map(int, u[5:7])
            assert L ^ R == 1 and [L, R][choices[0]] == int(u[-1])
            obs[p, i] = int(u[-1])
    assert next(data) == "Dyadic restriction kernel 38 [0, 3, 5, 6]"
    assert next(data) == "Dyadic restriction kernel 47 [0, 1, 4, 5]"
    vals = {}
    for p in (2, 383, 23):
        s = next(data).split(" ", 4)
        assert s[3] == str(p)
        vals[p] = ast.literal_eval(s[4])

    def bit(p, a):
        if p == 2:
            q = sum(obs[p, j] << j for j in range(3))
            v = sum(x << j for j, x in enumerate(vals[p]))
            if a == 1029:
                return dot(q, 1) ^ dot(v, 9)
            assert a == 1400
            return dot(q, 6) ^ dot(v, 12)
        packed = 0
        for i in range(4):
            h = a >> (2 * i) & 3
            if h:
                if (p, i) in obs:
                    x = obs[p, i]
                else:
                    assert h == 2
                    x = 2 * vals[p][i]
                packed |= x << (2 * i)
        return dot(a, packed)

    for name in ["baseA", "baseB"]:
        rows = []
        for _ in range(8):
            w = next(data).split()
            assert w[0] == "Equation"
            p, a, u, b = map(int, w[1:])
            assert response(p, a) == u and bit(p, a) == b
            rows.append((u, b))
        assert (
            ast.literal_eval(
                lean.split("def " + name + " : List (Nat × Nat) :=")[1]
                .strip()
                .splitlines()[0]
            )
            == rows
        )
        assert solve(rows) == [87]
        for j in range(8):
            assert len(solve(rows[:j] + rows[j + 1 :])) == 2
            assert 87 not in solve(
                rows[:j] + [(rows[j][0], 1 - rows[j][1])] + rows[j + 1 :]
            )
    bits = []
    for p, a, u in candidates["tests"]:
        assert u == response(p, a)
        bits.append(dot(87, u))
        if p != 2:
            assert bit(p, a) == bits[-1]
    assert bits == [0, 1, 0, 0, 0, 1, 0, 0]
    assert list(data) == ["Reference bits " + str(bits), "Unique twist 87"]


inspect(log)
count = 0
for j, s in enumerate(log):
    if s.startswith("  test ") or s.startswith("Equation "):
        corrupt = log[:]
        corrupt[j] = s.rsplit(" ", 1)[0] + " " + str(int(s.split()[-1]) ^ 1)
        try:
            inspect(corrupt)
        except AssertionError:
            count += 1
        else:
            raise ValueError("Undetected mutation")
print(
    "Ledger, response masks, Lean inputs, uniqueness and single-row omissions verified."
)
print("Detected", count, "individual toggles of selected classes and equation bits.")
