"""Simultaneous obstruction for the two approximation systems and 264 primitive elements."""

from math import prod
from gmpy2 import mpz, legendre, is_prime
from batch import HERE, labels
from classes import S
from predict import beta
from glue import pivots
from norm import norm, field, constant
from audit import trials
from extend import adjusted, elements
from argparse import ArgumentParser


def elimination(rows, n):
    basis = {}
    for j, x in enumerate(rows):
        y = 1 << j
        while x:
            k = x.bit_length() - 1
            if k not in basis:
                basis[k] = x, y
                break
            a, b = basis[k]
            x, y = x ^ a, y ^ b
    for i in range(n, n + 4):
        x, y = 1 << i, 0
        while x:
            a, b = basis[x.bit_length() - 1]
            x, y = x ^ a, y ^ b
        yield [j for j in range(len(rows)) if y >> j & 1]


def lean(rows, sol, n):
    ss = [
        "import Std",
        "/- Mikita Aharodni. The input rows are computed from the trial norms,",
        "   primitive elements and targets by combined.py. -/",
        "namespace S3457.All",
        "set_option maxHeartbeats 12000000",
        "set_option maxRecDepth 8192",
        "def total (v : List Nat) : Nat := v.foldl (fun x y => x ^^^ y) 0",
        "",
    ]
    for i, I in enumerate(sol):
        ss += [
            "def test" + str(i) + " : List Nat :=",
            "  [" + ",\n   ".join(str(rows[j]) for j in I) + "]",
            "theorem separate"
            + str(i)
            + " : total test"
            + str(i)
            + " = 2^"
            + str(n + i)
            + " := by decide +kernel",
            "#print axioms separate" + str(i),
            "",
        ]
    return "\n".join(ss + ["end S3457.All", ""])


def run(write):
    pr = [p for p in range(5001, 10800) if p not in S and is_prime(p)]
    P = prod(mpz(p) for p in pr)
    raw = []
    for trials0 in [trials, elements]:
        data = {}
        for name, f, h, c, _ in trials0():
            if trials0 == trials:
                T, G = field(*f, [(1, 0), (2, 0)] if f == (0, 0, 16) else [])
            else:
                T, G, _ = adjusted(f)
            data[name] = norm(T, G, h, c, P)
        assert len(data) == 72
        print(
            "Trial norms",
            len(data),
            "distinct residues",
            len(set(data.values())),
            flush=True,
        )
        if trials0 == elements:
            errors = [
                int(
                    b
                    * prod(
                        x % 5167
                        for k, x in data.items()
                        if k == "neg" or k.endswith("-" + str(i))
                    )
                    % 5167
                )
                for i, b in enumerate(beta())
            ]
            assert errors == [4105, 4321, 155, 3686] and all(
                legendre(x, 5167) == -1 for x in errors
            )
        raw += list(data.values())
    for l, m in labels():
        for k in (0, 16):
            raw.append(norm(*field(l, m, k), constant(1), [1] * 4, P))
    cols = list(dict.fromkeys(raw))
    ps = [p for p in pr if all(x % p for x in cols + beta())]
    print(
        "Elements", len(raw), "distinct", len(cols), "unit primes", len(ps), flush=True
    )
    rows = [
        sum(int(legendre(x, p) < 0) << i for i, x in enumerate(cols + beta()))
        for p in ps
    ]
    n = len(cols)
    a = pivots([x % (1 << n) for x in rows])
    b = pivots(rows)
    print("Ranks", a, b, flush=True)
    assert b == a + 4
    sol = list(elimination(rows, n))
    for j, I in enumerate(sol):
        print("separator", j, *[ps[k] for k in I])
    code = lean(rows, sol, n)
    if write:
        print(code, file=open("Combined.lean", "w"), end="")
    else:
        assert code == (HERE / "Combined.lean").read_text()


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument(
        "--write-lean",
        action="store_true",
        help="Write Combined.lean in the current directory.",
    )
    run(p.parse_args().write_lean)
