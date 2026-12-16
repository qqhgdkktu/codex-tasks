"""Choose a nonzero trace coefficient by testing an exact quadratic-field square."""

import pickle
import sys

from gmpy2 import legendre

import normsign as n
from normsign import log, mul, nbits, rootk, scale, sq
from traceform import intvec


def pick(m, i, t):
    n.setup(m, i)
    V, C, a, Z, D = pickle.load(open(f"w{m}-{i}-{t}.pkl", "rb"))
    F = pickle.load(open(f"f{m}-{i}-{t}.pkl", "rb"))
    n.R = [intvec(scale(a, d * d)) for a, d in zip(n.R, D)]
    # Sign detection with small modular characters before costly exact operations
    from gmpy2 import next_prime

    U = []
    p = 31000
    while len(U) < 35:
        p = int(next_prime(p))
        if legendre(n.k, p) != 1 or p % 4 != 3:
            continue
        U.append((p, pow(int(n.k), (p + 1) // 4, p)))

    def vector(v):
        A, B = v
        return [
            int(
                legendre(
                    (A.numerator * B.denominator + B.numerator * A.denominator * r)
                    * A.denominator
                    * B.denominator,
                    p,
                )
            )
            for p, r in U
        ]

    def vfast(v):
        A, B = v
        return [int(legendre(A % p + (B % p) * r, p)) for p, r in U]

    const = vector(scale(a, C / len(F)))
    for j, q in enumerate(F):
        if q == n.Z:
            continue
        z = {x * y for x, y in zip(vfast(q), const)} - {0}
        if len(z) == 1:
            sign = z.pop()
            val = scale(mul(q, a), C * sign / len(F))
            log("testing", j, sign, nbits(val))
            out = rootk(val)
            assert out and sq(out) == val
            log("good", j, sign, nbits(out))
            pickle.dump((j, sign, out), open(f"t{m}-{i}-{t}.pkl", "wb"))
            return
    raise ValueError("no base square even up to sign")


if __name__ == "__main__":
    pick(*map(int, sys.argv[1:4]))
