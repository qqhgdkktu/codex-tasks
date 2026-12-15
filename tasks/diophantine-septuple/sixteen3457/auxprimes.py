"""Find good primes freeing at least two split valuations or one inert variable."""

from sage.all import ZZ, kronecker_symbol, prime_range, Mod
from localpoints import d, e, alpha, basis
from midnorm import base
from rational import row
from marks import CHARTS
import json


def collect(c=1300, t=110):
    A = [[(q[0], q[l + 1]) for q in alpha[l][:4]] for l in [0, 1]]
    delta = {m: row(m) for l, m in CHARTS}
    split = []
    inert = [[], []]
    for p in prime_range(1009, 500000):
        if p in base:
            continue
        poss = []
        for l, k in enumerate([d, e]):
            if any(
                not q.denominator() % p
                or not y.denominator() % p
                or not (q * q - k * y * y).numerator() % p
                for q, y in A[l]
            ):
                continue
            if kronecker_symbol(k, p) < 0:
                if len(inert[l]) < t and all(
                    kronecker_symbol(
                        ZZ(basis[6]["coords"][j])
                        * (ZZ(basis[0]["coords"][j]) if l else 1),
                        p,
                    )
                    == 1
                    for j in range(4)
                ):
                    inert[l].append(int(p))
                continue
            r = ZZ(Mod(k, p).sqrt())
            for u in [r, -r]:
                bits = [kronecker_symbol(ZZ((a + u * b) % p), p) for a, b in A[l]]
                for i, m in CHARTS:
                    if i == l and all(
                        kronecker_symbol(v, p) == b for v, b in zip(delta[m][:4], bits)
                    ):
                        poss.append((l, m, int(u)))
        if len(poss) >= 2 and len(split) < c:
            split.append([int(p), poss])
        if len(split) >= c and all(len(g) >= t for g in inert):
            break
    print(len(split), [len(g) for g in inert], split[-1], flush=True)
    from collections import Counter

    print(Counter(m for p, ls in split for l, m, t in ls))
    json.dump(dict(split=split, inert=inert), open("primes.json", "w"))


if __name__ == "__main__":
    collect()
