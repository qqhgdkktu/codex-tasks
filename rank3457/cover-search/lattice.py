"""Use linear spans of locally admissible projective coordinates to restrict the box."""

import json
import math
import subprocess
import sys
from hashlib import sha256
from pathlib import Path

from sage.all import (
    GF,
    QQ,
    ZZ,
    PolynomialRing,
    identity_matrix,
    matrix,
    prime_range,
    prod,
)

R = PolynomialRing(ZZ, "x0,x1,x2,x3")


def read(path):
    lines = path.read_text().splitlines()
    assert len(lines) == int(lines[0]) + 1
    pol = [R(0) for _ in range(7)]
    for line in lines[1:]:
        *exponents, a, b, c, d, e, f, g = map(int, line.split())
        mon = prod(t**k for t, k in zip(R.gens(), exponents))
        pol = [q + v * mon for q, v in zip(pol, (a, b, c, d, e, f, g))]
    return pol


def substitute(pol, M, primes):
    data = {}
    v = list(M * matrix(R, 4, 1, R.gens()).column(0))
    for j, f in enumerate(pol):
        w = f(*v)
        content = math.gcd(*(int(c) for c in w.coefficients()))
        assert content
        if j == 0:
            den = content
        else:
            den = 1
            for p in primes:
                while content % (p * p) == 0:
                    content //= p * p
                    den *= p * p
        for e, c in w.dict().items():
            data.setdefault(tuple(e), [0] * 7)[j] = int(c) // den
    lines = [str(len(data))]
    for mon in sorted(data):
        lines.append(" ".join(map(str, (*mon, *data[mon]))))
    return ("\n".join(lines) + "\n").encode("ascii")


def reduce_columns(B):
    import cypari2

    P = cypari2.Pari()
    T = P.qflll(P.matrix(4, 4, [int(x) for x in B.list()]), 1)
    U = matrix(ZZ, 4, 4, lambda i, j: int(T[int(i), int(j)]))
    assert abs(U.det()) == 1
    return B * U


def restrict(S, primes, content):
    text = subprocess.run(
        [S, *map(str, primes)], input=content, stdout=subprocess.PIPE, check=True
    ).stdout.decode()
    rows = []
    B = identity_matrix(ZZ, 4)
    for line in text.splitlines():
        p, n, r, *vals = map(int, line.split())
        assert 0 < r < 4 and n
        ff = GF(p)
        allowed = matrix(ff, r, 4, vals)
        assert allowed.rank() == r
        A = (allowed * B.change_ring(ff).transpose().inverse()).echelon_form()
        piv = A.pivots()
        X = A.change_ring(ZZ)
        for i in range(4):
            if i not in piv:
                X = X.stack(p * identity_matrix(ZZ, 4)[i])
        assert abs(X.det()) == p ** (4 - r)
        B = reduce_columns(B * X.transpose())
        assert allowed.stack(B.change_ring(ff).transpose()).rank() == r
        rows.append({"p": p, "count": n, "rank": r, "rows": vals})
    return B, rows


def main(binary, source, dest):
    source, dest = map(Path, (source, dest))
    dest.mkdir(exist_ok=True)
    primes = list(map(int, prime_range(2, 132)))
    out = []
    for mask in range(32, 128):
        name = f"m{mask:03d}.in"
        path = source / name
        content = path.read_bytes()
        pol = read(path)
        M = identity_matrix(ZZ, 4)
        history = []
        passes = []
        active = primes[:]
        for k in range(5):
            B, rows = restrict(binary, active, content)
            if not rows:
                break
            M = reduce_columns(M * B)
            content = substitute(pol, M, primes)
            history.append([list(map(int, r)) for r in M.rows()])
            passes.append(rows)
            active = [r["p"] for r in rows]
        (dest / name).write_bytes(content)
        norm = max(sum(abs(t) for t in a) for a in M.change_ring(QQ).inverse().rows())
        bound = int((QQ(1025) / norm).ceil() - 1)
        out.append(
            {
                "mask": mask,
                "input_sha256": sha256(content).hexdigest(),
                "history": history,
                "passes": passes,
                "M": [list(map(int, r)) for r in M.rows()],
                "inverse_norm": str(norm),
                "original_bound_1024": bound,
            }
        )
        print(
            mask,
            "iterations",
            len(passes),
            "index",
            abs(M.det()),
            "bound",
            bound,
            flush=True,
        )
        (dest / "manifest.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main(*sys.argv[1:])
