"""Recompute the local cup-product witnesses and their finite binary checks."""

import json
import sys
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from pathlib import Path

from sage.all import GF, ZZ, hilbert_symbol, matrix, prime_range

if not __debug__:
    raise SystemExit("Enable assertions.")
HERE = Path(__file__).resolve().parent
U = HERE.parent / "upper3457"
sys.path.insert(0, str(U))
from batch import labels
from classes import D, S, dct, load
from gmpy2 import legendre

A = [tuple(r) for r in json.loads((U / "selection.json").read_text())["fields"]]


@lru_cache(None)
def roots(l, p):
    # Explicit Hensel lifting over the integers. Only odd split primes are used.
    d = ZZ(D[l])
    z = ZZ(GF(p)(d).sqrt())
    z = min(z, p - z)
    mod = ZZ(p)
    for _ in range(8):
        mod = mod**2
        z = (z - (z * z - d) * ((2 * z).inverse_mod(mod))) % mod
    assert (z * z - d) % mod == 0
    return mod, (z, -z)


def minor(l, a, quartic):
    dim = 6 if quartic else 10
    rows = []
    items = []
    for p in S[1:]:
        if legendre(D[l], p) != 1:
            continue
        mod, zs = roots(l, p)
        for sg, z in enumerate(zs):
            vals = [(ZZ(x) + z * ZZ(y)) % mod for x, y in a]
            assert min(vals) > 0
            if quartic:
                t, u = vals.pop(1).val_unit(ZZ(p))
                if t % 2 or legendre(int(u), p) < 0:
                    continue
            bits = [
                int(hilbert_symbol(x, y, p) == -1)
                for x, y in combinations_with_replacement(vals, 2)
            ]
            if matrix(GF(2), rows + [bits]).rank() > len(rows):
                rows.append(bits)
                items.append([p, sg, sum(v << j for j, v in enumerate(bits))])
                if len(rows) == dim:
                    C = matrix(GF(2), rows)
                    assert C.is_invertible()
                    return items, [
                        sum(int(v) << j for j, v in enumerate(r))
                        for r in C.inverse().rows()
                    ]
    raise AssertionError("missing cup rank")


def connect():
    coord = [list(map(int, t["coords"][:4])) for t in dct["basis"][:4]]
    nums = list(D.values()) + [x for row in coord for x in row]
    P = [int(p) for p in prime_range(3, 2400) if all(t % p for t in nums)]
    cols = {x: [int(legendre(x, p) < 0) for p in P] for x in nums}
    base = [cols[d] for d in D.values()]
    V = [[[0] * len(P)] * 4]
    for v in coord:
        V.extend(
            [[[a ^ b for a, b in zip(u, cols[x])] for u, x in zip(w, v)] for w in V]
        )

    def rank(h, k):
        return matrix(GF(2), base + V[h] + V[k]).rank()

    for I in [g for j in range(1, 5) for g in combinations(range(4), j)]:
        H = {0}
        for j in I:
            H |= {v ^ 15 ^ (1 << j) for v in H}
        assert len(H) == 2 ** len(I)
        assert all(rank(h, 0) == 9 for h in H if h)
        first = 15 ^ (1 << I[0])
        group = {0, first}
        attached = []
        while group != H:
            r, s, t = next(
                (r, s, t)
                for t in sorted(H - group)
                for r, s in combinations(sorted(group), 2)
                if rank(r ^ s, r ^ t) == 13
            )
            group.add(t)
            attached.append([r, s, t])
        print("free indices", list(I), "start", 0, first, "triples", attached)


def lean_text(rows):
    out = [
        "import Std",
        "/- Mikita Aharodni. The six local rows are computed by descent.py. -/",
        "namespace S3457.Cups",
        "def combine (rows : List Nat) (mask : Nat) : Nat :=",
        "  (rows.zipIdx).foldl (fun v r => if mask.testBit r.2 then v ^^^ r.1 else v) 0",
        "def basis : List Nat := [1,2,4,8,16,32]",
    ]
    for i, (r, m) in enumerate(rows):
        out.extend(
            [
                f"def rows{i} : List Nat := {[x[2] for x in r]}",
                f"def masks{i} : List Nat := {m}",
                f"theorem spans{i} : masks{i}.map (combine rows{i}) = basis := by decide +kernel",
                f"#print axioms spans{i}",
            ]
        )
    out += ["#check @spans0", "#print spans0", "end S3457.Cups"]
    return "\n".join(out) + "\n"


def run():
    connect()
    old = {}
    new = []
    for l, m in labels():
        a = load(l, m)[0]
        old[l, m] = minor(l, a, False)
    print(
        "K: rank ten",
        len(old),
        "middle models, largest pivot prime",
        max(t[0] for v, w in old.values() for t in v),
    )
    for i, (l, m, k) in enumerate(A):
        z = minor(l, load(l, m)[0], True)
        new.append(z)
        print("R", i, "rank six, rows", z[0])
    print(
        "R: rank six",
        len(new),
        "models, largest pivot prime",
        max(t[0] for v, w in new for t in v),
    )
    s = lean_text(new)
    if sys.argv[1:] == ["--write-lean"]:
        (HERE / "Cups.lean").write_text(s)
    else:
        assert s == (HERE / "Cups.lean").read_text()


if __name__ == "__main__":
    run()
