"""Verify the quartic witnesses and their three remaining norm conditions."""

from sage.all import ZZ, QuadraticField, vector, gcd, Qp, RealIntervalField
from localpoints import d, e, dual, alpha_at
from rational import row
from quartic import adjustlattice, outside, getroot, num, base
from direct import oddhs, ph
import json

if not __debug__:
    raise SystemExit("Assertions required")


def run():
    data = json.load(open("midnorm.json"))
    cert = json.load(open("quartic.json"))
    counts = [0, 0]
    for group in data["charts"]:
        l, m = group["l"], group["m"]
        k = (d, e)[l]
        K = QuadraticField(k, "r")
        al = [v * t for v, t in zip(alpha_at(l, K.gen())[:4], row(m)[:4])]
        P = set(map(ZZ, base[1:]))
        H = []
        for j, q in enumerate(group["items"]):
            x, y = getroot(K, m, j)
            b = ZZ(q["x"]) + ZZ(q["y"]) * K.gen()
            assert x * x - al[0] * y * y == b
            B, L, t, G = adjustlattice(k, K, al[0], x, y)
            z = cert[str(m)][j]
            f, a0, a1, w = map(ZZ, z["pre"])
            a = vector(ZZ, [a0, a1])
            assert w and gcd([a0, a1, w]) == 1
            assert outside(f) == 1 and a * G * a == f * w * w
            assert abs(B.det()) == t and G.det() == -k
            r = B.transpose() * a
            h = (r[0] + K.gen() * r[1]) / L
            assert h.norm() * L**2 == f * t * w * w
            for line in z["terms"]:
                x0, y0, u, v = map(ZZ, line)
                assert v and x0 * x0 - k * y0 * y0 == u * v * v
                extra = gcd([x0, y0, v])
                P.update(outside(extra).prime_divisors())
                P.update(outside(u).prime_divisors())
                h *= x0 + y0 * K.gen()
            U = h * x
            V = h * y
            assert U * U - al[0] * V * V == h * h * b
            H.append((U, V))
            counts[0] += 1
        assert all(p.is_prime(proof=True) for p in P)
        n = 0
        for p in [0] + sorted(P):
            if not p:
                D = F = RealIntervalField(32000)
                r0 = F(k).sqrt()
            else:
                F = Qp(p, 320 if p < 7 else 90)
                D, r0 = dual(p, F, k)
            for r in [r0, -r0] if D == F else [r0]:
                A = [num(a, r) for a in al]
                if not p:
                    assert all(not a.contains_zero() for a in A)
                else:
                    assert all(a and a.precision_relative() > 20 for a in A)
                if (p and not A[0].is_square()) or (not p and A[0] < 0):
                    continue
                s = A[0].sqrt()
                for b in A[1:]:
                    for U, V in H:
                        for a in [s, -s]:
                            q = num(U, r) + num(V, r) * a
                            if not p:
                                assert not q.contains_zero() and (q > 0 or b > 0)
                            else:
                                assert q and q.precision_relative() > 15
                                assert (ph(q, b, l) if p == 2 else oddhs(q, b)) == 1, (
                                    m,
                                    p,
                                )
                            n += 1
        counts[1] += n
        print(
            "verified quartic", l, m, len(P), "primes,", n, "split symbols", flush=True
        )
    assert counts[0] == 28
    print(counts[0], "quartic witnesses,", counts[1], "split symbols, all positive")


if __name__ == "__main__":
    run()
