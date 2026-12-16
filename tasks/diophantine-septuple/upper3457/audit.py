"""Recompute 72 trial norms and four independent obstructions to recombination."""

from argparse import ArgumentParser
from hashlib import sha256
from math import prod
from zipfile import ZipFile
from gmpy2 import mpz, legendre, is_prime
import json
from batch import HERE, labels
from classes import S, E, bit
from norm import norm, tower_norm, field, vec, constant
from predict import beta
from glue import pivots


def trials():
    with ZipFile(HERE / "trials.zip") as archive:
        z = json.loads(archive.read("inputs.json"))
        real = json.loads(archive.read("real-input.json"))
    for name, obj in sorted(z.items()):
        F = tuple(map(int, name.split("-")[:3]))
        a = list(map(vec, obj["x"]))
        assert (
            len(a) == 5 and all(len(r) == 32 for r in a) and all(any(r) for r in a[1:])
        )
        yield name, F, a[0], a[1:], {int(p): v for p, v in obj["want"].items()}
    yield (
        "neg",
        tuple(real["field"]),
        constant(mpz(real["constant"], 16)),
        [mpz(real["linear"], 16)] * 4,
        {},
    )


def compute(recs, mod, quick):
    residues = {}
    exact = {}
    for name, F, H, C, want in recs:
        assert F[:2] in labels() and F[2] in (0, 16)
        G = field(*F, [(1, 0), (2, 0)] if F == (0, 0, 16) else [])
        z = tower_norm(*G, H, C, mod)
        residues[name] = z
        if quick:
            continue
        N = norm(*G, H, C)
        assert N and N % mod == z and (N < 0) == (name == "neg")
        assert set(want) <= set(S)
        for p in S + E:
            assert bit(N, p) == want.get(p, 0), (name, p)
        raw = bytes([int(N < 0)]) + abs(N).to_bytes((N.bit_length() + 7) // 8, "big")
        print(name, N.bit_length(), int(N < 0), sha256(raw).hexdigest(), flush=True)
        exact[name] = N
    if not quick:
        assert len(set(exact.values())) == 66
    return residues


def invert(rows):
    # Find witnesses for the four last coordinate functionals.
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
    assert len(basis) == 70
    for i in range(66, 70):
        x, y = 1 << i, 0
        while x:
            a, b = basis[x.bit_length() - 1]
            x, y = x ^ a, y ^ b
        yield [j for j in range(len(rows)) if y >> j & 1]


def lean(rows, sol):
    data = ",\n   ".join("[" + ", ".join(str(rows[j]) for j in I) + "]" for I in sol)
    return (
        """import Std
/- Mikita Aharodni. Each input integer packs 70 Legendre bits at one prime.
   The columns represent 66 norms and four target classes, in that order.
   The arithmetic leading to these rows is verified by audit.py outside Lean. -/
namespace S3457
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
def witnesses : List (List Nat) :=
  ["""
        + data
        + """]

def total (v : List Nat) : Nat := v.foldl (fun x y => x ^^^ y) 0

theorem fourSeparators :
    witnesses.map total = [2^66, 2^67, 2^68, 2^69] := by decide +kernel

#print axioms fourSeparators
end S3457
"""
    )


def main(quick, write):
    if not __debug__:
        raise SystemExit("Enable assertions.")
    recs = list(trials())
    assert len(recs) == 72 and len(S) == 72 and len(E) == 165
    print(
        "Trial records",
        len(recs),
        "field labels",
        len(set(t[1] for t in recs)),
        flush=True,
    )
    primes = [p for p in range(3, 1368) if is_prime(p) and p not in S + E]
    M = prod(mpz(p) for p in primes + [1567]) ** 2 * 1000000007
    data = compute(recs, M, quick)
    B = beta()
    assert len(B) == 4 and all(b < 0 and not (bit(b, 106207) & 2) for b in B)
    for i, b in enumerate(B):
        keys = [k for k in data if k == "neg" or k.endswith("-" + str(i))]
        n = mpz(b)
        for k in keys:
            n = n * data[k] % M
        if not quick:
            for p in S:
                c = bit(b, p)
                for k, _, _, _, want in recs:
                    if k in keys:
                        c ^= want.get(p, 0)
                assert c == 0
        assert n % 37 == [31, 13, 31, 8][i] and legendre(n, 37) == -1
        q = [1063, 197, 613, 1567][i]
        assert n % q == 0 and n % (q * q) != 0
        print(
            "target",
            i,
            "factors",
            len(keys),
            "product times beta mod 37",
            int(n % 37),
            "valuation one at",
            q,
        )
    cols = list(dict.fromkeys(data.values()))
    ps = [p for p in primes if all(x % p for x in cols + B)]
    assert len(ps) == 76 and len(cols) == 66
    rows = [
        sum(int(legendre(x, p) < 0) << j for j, x in enumerate(cols + B)) for p in ps
    ]
    ranks = [pivots([x % (1 << k) for x in rows]) for k in (66, 70)]
    assert ranks == [66, 70]
    print("Legendre rows", len(rows), "ranks", *ranks)
    sep = list(invert(rows))
    for j, I in enumerate(sep):
        print("separator", j, *[ps[k] for k in I])
    code = lean(rows, sep)
    if write:
        print(code, end="", file=open("Separators.lean", "w"))
    else:
        assert code == (HERE / "Separators.lean").read_text()
    if not quick:
        print(
            "All 72 exact norms verified at 72 support primes, 165 auxiliary primes and infinity."
        )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument(
        "--quick", action="store_true", help="Only compute the modular witnesses."
    )
    p.add_argument(
        "--write-lean",
        action="store_true",
        help="Generate Separators.lean in the current directory.",
    )
    a = p.parse_args()
    main(a.quick, a.write_lean)
