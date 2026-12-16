"""Independence of the four second-stage radicals, even modulo base constants."""

from paths import OLD_DATA, load
from sage.all import ZZ, QQ, prod
from vertical import model, charts
from gmpy2 import legendre


def check(m):
    k, al, C, _ = model(m)
    norms = [QQ(str(a * a - k * b * b)) for a, b in al]
    for mask in range(1, 16):
        assert not prod(u for j, u in enumerate(norms) if mask >> j & 1).is_square()
    print("mark", m, "four independent rational norm classes")
    V = {0}
    assert len(C) == 4 and all(len(c) == 16 for c in C)
    for p, t, roots, _ in load(OLD_DATA / f"chi-{m}.json")[:22]:
        assert ZZ(p).is_prime(proof=True) and p > 2 and (t * t - k) % p == 0 and t % p

        def fp(x):
            return int(x.numerator) * pow(int(x.denominator), -1, p) % p

        def ev(z):
            a, b = z
            return (fp(a) + t * fp(b)) % p

        basis = [1]
        assert len(roots) == len(al) == 4
        for u, w in zip(roots, al):
            assert u % p and (u * u - ev(w)) % p == 0
            basis += [x * u % p for x in basis]
        data = [[v * ev(a) % p for a, v in zip(c, basis)] for c in C]
        chi = []
        for j in range(16):
            vals = [
                legendre(
                    sum((-1) ** ((j & h).bit_count()) * x for h, x in enumerate(z)), p
                )
                for z in data
            ]
            if 0 in vals:
                break
            chi.append(sum(int(q < 0) << i for i, q in enumerate(vals)))
        if len(chi) != 16:
            continue
        for j in range(1, 16):
            z = chi[j] ^ chi[0]
            if z in V:
                continue
            print("mark, prime, root in K, sign change, difference", m, p, t, j, z)
            V |= {a ^ z for a in V}
        if len(V) == 16:
            break
    assert len(V) == 16


if __name__ == "__main__":
    for m in charts:
        check(m)
    print("All seven relative degrees are 16, including arbitrary base twists.")
