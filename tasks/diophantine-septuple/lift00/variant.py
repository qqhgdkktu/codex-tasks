"""One norm-one modification forces the three subfields for both signs."""

import witness
from exact import Elem, d, decode, out, primitive, r2, rad, read

C = 371375012


def main():
    assert C == 188 * 1975399 and C % 409 == 149
    rad[16] = r2
    one = Elem([1]).put(16)
    u = Elem([C]).put(16, 8)
    x, y = 1 - C * C * r2[0], -C * C * r2[1]
    h = x * x - d * y * y
    inv = Elem([x, -y], h) if h > 0 else Elem([-x, y], -h)
    lam = (one + u) * (one + u) * inv.put(16)
    assert (one - u) * lam == one + u and lam.norm() == one.part(0, 8)
    U = decode(read(out / "U2.json"))
    V = decode(read(out / "U3.json"))
    W = U.norm()
    A = lam * U
    primitive(A)
    assert A.norm() == W
    for e in [1, -1]:
        S = (
            A.put(32)
            + V.part(0, 8).put(32).scale(e)
            + V.part(8, 16).put(32, 16).scale(e)
        )
        tau = S.part(0, 8).scale(2)
        primitive(S)
        assert any(tau.n) and S.norm().norm() == W * (tau * tau)
    cases = [
        ([6599, 814, 1319, 4, 3232, 266, 1, 2676], 0, 8, 0, 8, (-1, 0), [0, 1]),
        ([12041, 5742, 10844, 8, 5525, 4904, 316, 1], 0, 4, 1, 4, (2, 1), [0, 1]),
        (
            [1975399, 1417582, 591630, 12, 666137, 443778, 134086, 1],
            1,
            5,
            2,
            12,
            (1, 0),
            [1],
        ),
        ([409, 291, 390, 12, 85, 39, 80, 1], 0, 4, 1, 12, (1, 0), [0]),
    ]

    def bit(i, j):
        return (i & j).bit_count() % 2

    seen = {0: set(), 1: set()}
    for br, s, t, j, field, target, signs in cases:
        assert (s ^ t) & 3 == 0 and br[3] in (4, 8, 12)
        assert [f for f in (4, 8, 12) if not bit(f, br[3]) and bit(f, s ^ t)] == [field]
        x = witness.at(br, s, j, C)
        y = witness.at(br, t, j, C)
        for e in signs:
            assert (x[e], y[e]) == target and (x[e] - y[e]) % 2
            seen[e].add(field)
        if br[0] == 409:
            assert (x[-1], y[-1]) == (226, 168)
        print(
            "variant",
            br[0],
            "orders (+,-)",
            x[:2],
            y[:2],
            "residue norms",
            x[-1],
            y[-1],
        )
    assert seen[0] == seen[1] == {4, 8, 12}
    print("Modified U2: both signs require factors from all three subfields.")


if __name__ == "__main__":
    main()
