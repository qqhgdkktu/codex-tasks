"""Verify the intermediate norms directly without the S-unit computation.
Use PARI local Hilbert symbols at 2 in addition to the odd local tests.
"""

import json
from sage.all import ZZ, QQ, Qp, RealIntervalField, prod, gcd
from localpoints import d, e, dual, alpha_at, basis, S
from direct import oddhs, ph

if not __debug__:
    raise SystemExit("Assertions required")


def delta(m, i):
    return prod(ZZ(t["coords"][i]) for j, t in enumerate(basis) if (m >> j) & 1)


def strip(n, P):
    assert n
    for p in P:
        if n % p == 0:
            n = n.prime_to_m_part(p)
    return abs(n)


def run():
    data = json.load(open("midnorm.json"))
    norms = [ZZ(1)] * 4
    expected = [(0, 47), (0, 50), (0, 38), (1, 34), (1, 37), (1, 43), (1, 42)]
    assert [(t["l"], t["m"]) for t in data["charts"]] == expected
    count = 0
    known = set(map(ZZ, data["P"]))
    assert all(p.is_prime(proof=True) for p in known if p > 0)
    for E in data["charts"]:
        l, m = E["l"], E["m"]
        k = (d, e)[l]
        items = [(ZZ(r["x"]), ZZ(r["y"])) for r in E["items"]]
        assert len(items) == 4
        P = set(S) | set(k.prime_divisors())
        for i, rec in enumerate(E["items"]):
            X, Y = ZZ(1), ZZ(0)
            for x, y, t, z in [list(map(ZZ, r)) for r in rec["terms"]]:
                assert x * x - k * y * y == t * z * z
                assert z
                P.update(gcd([x, y, z]).prime_divisors())
                P.update(p for p in known if p > 0 and not t % p)
                assert strip(t, P) == 1
                X, Y = X * x + k * Y * y, X * y + Y * x
            a, b = items[i]
            assert a * Y == b * X and QQ((X, a)).is_square()
            norms[i] *= a * a - k * b * b
        assert all(p.is_prime(proof=True) for p in P)
        # Omitted primes may divide z but then only one of the conjugate
        # primitive numerators is divisible and its valuation is even.
        cnt = 0
        for p in [0] + sorted(P):
            if p == 0:
                F = K = RealIntervalField(20000)
                u = F(k).sqrt()
            else:
                F = Qp(p, 240 if p < 7 else 90)
                K, u = dual(p, F, k)
            for r in [u, -u] if F == K else [u]:
                al = alpha_at(l, r)
                for i, (X, Y) in enumerate(items):
                    for j in range(4):
                        x = X + Y * r
                        a = al[j] * delta(m, j)
                        if p == 0:
                            assert not a.contains_zero() and not x.contains_zero()
                            assert x > 0 or a > 0
                        else:
                            assert (
                                min(x.precision_relative(), a.precision_relative()) > 16
                            )
                            assert (ph(a, x, l) if p == 2 else oddhs(a, x)) == 1, (
                                l,
                                m,
                                i,
                                j,
                                p,
                            )
                        cnt += 1
        print("verified", l, m, len(P), "primes,", cnt, "local symbols", flush=True)
        count += cnt
    for i, n in enumerate(norms):
        assert (n * delta(112, i)).is_square()
    print("four rational norm identities and", count, "local symbols verified")


if __name__ == "__main__":
    run()
