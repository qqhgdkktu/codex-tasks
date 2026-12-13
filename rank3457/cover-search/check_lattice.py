"""Cross-check lattice changes on the finite projective charts and over Q.

The C++ span code normalizes the first nonzero coordinate. Here the last
nonzero coordinate is 1, and all projective points are tested independently.
Run with Sage and NumPy, passing the original and the lattice directories.
"""

import json
import sys
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import isqrt, prod
from pathlib import Path

import numpy as np
from lattice import read, substitute
from sage.all import GF, QQ, ZZ, identity_matrix, matrix, prime_range


def decode(raw):
    lines = raw.decode().splitlines()
    assert len(lines) == int(lines[0]) + 1
    terms = []
    for line in lines[1:]:
        v = list(map(int, line.split()))
        assert len(v) == 11 and all(t >= 0 for t in v[:4]) and sum(v[:4]) == 4
        terms.append((v[:4], v[4:]))
    return terms


def value(terms, x):
    out = [0] * 7
    for e, coeff in terms:
        a = prod(v**i for v, i in zip(x, e))
        for j, c in enumerate(coeff):
            out[j] += c * a
    return out


def substitution(original, transformed, M):
    scales = [None] * 7
    rows = [list(map(int, r)) for r in M.rows()]
    # The integer simplex is unisolvent for dehomogenized total degree four.
    for a, b, c in product(range(5), repeat=3):
        if a + b + c > 4:
            continue
        x = (a, b, c, 1)
        y = [sum(z * t for z, t in zip(row, x)) for row in rows]
        for j, (s, t) in enumerate(zip(value(original, y), value(transformed, x))):
            if not t:
                assert not s
            else:
                q = Q(s, t)
                assert q and scales[j] in (None, q)
                scales[j] = q
    assert all(scales)
    for q in scales[1:]:
        assert (
            q > 0
            and isqrt(q.numerator) ** 2 == q.numerator
            and isqrt(q.denominator) ** 2 == q.denominator
        )


def check_place(terms, record, step):
    p = record["p"]
    r = record["rank"]
    field = GF(p)
    A = matrix(field, r, 4, record["rows"])
    assert A.rank() == r == A.stack(step.change_ring(field).transpose()).rank()
    ann = np.array(
        A.right_kernel().basis_matrix().change_ring(ZZ).rows(), dtype=np.int64
    )
    ex = np.array([e for e, _ in terms], dtype=np.int64)
    coeff = np.array([[z % p for z in v] for _, v in terms], dtype=np.int64)
    sq = np.zeros(p, dtype=bool)
    sq[np.arange(p) ** 2 % p] = True
    powers = np.arange(p, dtype=np.int64)[None, :] ** np.arange(5)[:, None] % p
    count = 0
    for j in range(4):
        # Normalize the final nonzero entry x_j=1, with later entries zero.
        sizes = [p if k < j else 1 for k in range(4)]
        samples = [np.arange(p) if k < j else np.array([int(k == j)]) for k in range(4)]
        arr = [powers[e, :][:, xs] for e, xs in zip(ex.T, samples)]
        left = (
            arr[0][:, :, None] * arr[1][:, None, :] * coeff[:, 0, None, None]
        ).reshape(len(terms), -1)
        right = (arr[2][:, :, None] * arr[3][:, None, :]).reshape(len(terms), -1)
        grid = (left.T @ right).reshape(sizes)
        where = np.nonzero(grid % p == 0)
        x = np.stack([a[idx] for a, idx in zip(samples, where)])
        vals = np.ones((len(terms), x.shape[1]), dtype=np.int64)
        for k in range(4):
            vals *= powers[ex[:, k, None], x[k, None, :]]
        valid = np.all(sq[(coeff[:, 1:].T @ vals) % p], axis=0)
        pts = x[:, valid]
        assert not np.any((ann @ pts) % p)
        count += pts.shape[1]
    assert count == record["count"]
    return p ** (4 - r)


def main(source, dest):
    rows = json.loads((dest / "manifest.json").read_text())
    first = json.loads((source / "manifest.json").read_text())
    assert [r["mask"] for r in rows] == list(range(32, 128))
    assert [r["mask"] for r in first] == list(range(32, 128))
    total = 0
    bounds = []
    for row, source_row in zip(rows, first):
        mask = row["mask"]
        name = f"m{mask:03d}.in"
        raw = (source / name).read_bytes()
        assert sha256(raw).hexdigest() == source_row["input_sha256"]
        original = terms = decode(raw)
        M = identity_matrix(ZZ, 4)
        assert len(row["history"]) == len(row["passes"])
        for j, (records, mat) in enumerate(zip(row["passes"], row["history"])):
            nxt = matrix(ZZ, mat)
            step = (M.change_ring(QQ).inverse() * nxt).change_ring(ZZ)
            assert all(
                index in prime_range(2, 132) for index in {r["p"] for r in records}
            )
            assert len({r["p"] for r in records}) == len(records)
            assert prod(check_place(terms, r, step) for r in records) == abs(step.det())
            total += len(records)
            M = nxt
            raw = substitute(
                read(source / name), M, list(map(int, prime_range(2, 132)))
            )
            terms = decode(raw)
            substitution(original, terms, M)
        assert M == matrix(ZZ, row["M"])
        assert sha256(raw).hexdigest() == row["input_sha256"]
        if not (dest / name).exists():
            (dest / name).write_bytes(raw)
        assert raw == (dest / name).read_bytes()
        norm = max(sum(map(abs, r)) for r in M.change_ring(QQ).inverse().rows())
        assert norm == QQ(row["inverse_norm"])
        bound = row["original_bound_1024"]
        assert bound * norm < 1025 <= (bound + 1) * norm
        bounds.append((bound, mask))
    print("verified", len(rows), "charts and", total, "local subspace checks")
    print("improved beyond 2048", sum(t > 2048 for t, _ in bounds))
    print(
        "largest original-coordinate lift bounds at transformed height 1024",
        sorted(bounds, reverse=True)[:10],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main(*map(Path, sys.argv[1:]))
