"""The anchor curve from torsion3457/base/verify.py. Exact rank and saturation."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt, prod

V = tuple(
    map(
        Q,
        [
            "-181808800736923360/103234096766200689",
            "-55/36",
            "-27/20",
            "1472041960599823717/3004892616524890580",
            "5/9",
            "16496323485300585792/29072855521122340205",
        ],
    )
)
BASE = V[1], V[2], V[4]
ROOTS = (-2673, 972, 1100)
P = (Q(0), Q(53460))
S = (Q(1296), Q(15876))
A, B, C = 601, -4469256, 2857971600
R = 2048
F = (1, 0, 8938512, -22863772800, 13103685467136)
G = (0, 4, 2404, -17877024, 11431886400)
D = 12395059228326297600
BEZOUT = (
    (
        12395059228326297600,
        117200216885466424393728,
        161624719653753095019675648,
        -232534461449335080143654092800,
        -29300054221366606098432,
        -50495193739673281243054080,
        -233517648077877737304276074496,
        266540301091685842263862067331072,
    ),
    (0, -12, -4808, 72952900, 3, -601, 22346280, -82537278912),
)
K = 3687195139194178502656
U = 11


def square(x):
    return (
        x >= 0
        and isqrt(x.numerator * x.denominator) ** 2 == x.numerator * x.denominator
    )


def law(p=None):
    if p is None:
        norm = lambda x: x
        div = lambda a, b: Q(a, b)
    else:
        norm = lambda x: x % p
        div = lambda a, b: (a * pow(b, -1, p)) % p

    def add(T, W):
        if T is None:
            return W
        if W is None:
            return T
        x, y = T
        w, z = W
        if x == w:
            if norm(y + z) == 0:
                return None
            m = div(3 * x * x + 2 * A * x + B, 2 * y)
        else:
            m = div(z - y, w - x)
        a = norm(m * m - A - x - w)
        return a, norm(m * (w - a) - z)

    def mul(n, T):
        X = None
        for bit in bin(n)[2:]:
            X = add(X, X)
            if bit == "1":
                X = add(X, T)
        return X

    return add, mul


def initial():
    assert (
        0 not in V
        and len(set(V)) == 6
        and all(square(1 + x * y) for x, y in combinations(V, 2))
    )
    assert 1296 * prod(BASE) == 1485 and sorted(-1485 / t for t in BASE) == list(ROOTS)
    assert all(not square(1 + t * t) for t in BASE)
    assert all(any(not square(1 - u / t) for u in BASE) for t in BASE)
    assert prod(1 + x * y for x, y in combinations(BASE, 2)) == Q(49, 144) ** 2
    assert (A, B, C) == (
        -sum(ROOTS),
        sum(x * y for x, y in combinations(ROOTS, 2)),
        -prod(ROOTS),
    )
    assert all(y * y == prod(x - r for r in ROOTS) for x, y in (P, S))
    add, mul = law()
    assert mul(3, S) is None
    assert tuple(add(mul(5, P), mul(j, S))[0] / 1485 for j in (0, 1, 2)) == (
        V[0],
        V[3],
        V[5],
    )
    assert tuple(add(mul(3, P), mul(j, S))[0] / 1485 for j in (0, 1, 2)) == tuple(
        map(Q, ("96305/158404", "23144992/59202405", "-31157568/20220605"))
    )
    for p, n in [(13, 12), (17, 24)]:
        assert len({r % p for r in ROOTS}) == 3
        assert (
            1
            + sum(
                (y * y - prod(x - r for r in ROOTS)) % p == 0
                for x, y in product(range(p), repeat=2)
            )
            == n
        )
    print("15 pair checks, order-three orbit, reduction sizes 12 and 24")


def two_descent():
    assert (ROOTS[1] - ROOTS[0], ROOTS[2] - ROOTS[0], ROOTS[2] - ROOTS[1]) == (
        3**6 * 5,
        7**3 * 11,
        2**7,
    )
    candidates = {
        (u * w, s * u, s * w)
        for u in (1, 3, 5, 15)
        for w in (1, 7, 11, 77)
        for s in (-2, -1, 1, 2)
    }
    counts = [len(candidates)]
    for p, n in ((2, 16), (3, 9), (5, 25)):
        squares = {x * x % n for x in range(n)}
        survivors = set()
        for d in candidates:
            classes = [{a * x % n for x in squares} for a in d]
            if any(
                (u % p or b % p)
                and all((u - b * b * r) % n in t for r, t in zip(ROOTS, classes))
                for u, b in product(range(n), repeat=2)
            ):
                survivors.add(d)
        candidates = survivors
        counts.append(len(candidates))
    assert counts == [64, 24, 12, 8]
    for W in [(1, 1, 1)] + [
        tuple(prod(e - r for r in ROOTS if r != e) if e == x else e - x for x in ROOTS)
        for e in ROOTS
    ]:
        assert any(all(square(b * a) for b, a in zip(W, d)) for d in candidates)
    print("2-descent", counts)
    return sorted(candidates)


def bezout():
    assert F == (1, 0, -2 * B, -8 * C, B * B - 4 * A * C) and G == (
        0,
        4,
        4 * A,
        4 * B,
        4 * C,
    )
    for j, row in enumerate(BEZOUT):
        coeff = [0] * 8
        for q, H in ((row[:4], F), (row[4:], G)):
            for a, x in enumerate(q):
                for b, y in enumerate(H):
                    coeff[a + b] += x * y
        assert coeff == [D if l == 7 * j else 0 for l in range(8)]
        assert (
            R ** (7 * j)
            * sum(Q(abs(c), R ** (i % 4 + i // 4)) for i, c in enumerate(row))
            <= K
        )
    for j, H in enumerate((F, G)):
        assert R**j * sum(Q(abs(c), R**i) for i, c in enumerate(H)) <= U
    print("duplication constants", K, U)


def H(T):
    if T is None:
        return 1
    x = T[0]
    return max(abs(x.numerator), R * x.denominator)


def primitive(candidates):
    _add, mul = law()
    L = H(mul(16, P))
    assert K * 2 ** (3 * 256 * 2) < L**3 and U * L**3 < 2 ** (3 * 256 * 3)
    bound = 2**25
    assert bound**3 > 8 * K
    values = set()
    for u, v, w in candidates:
        for b in range(1, isqrt(bound // R) + 1):
            for j in range(1, isqrt((bound - ROOTS[0] * b * b) // u) + 1):
                n = ROOTS[0] * b * b + u * j * j
                if gcd(n, b) != 1 or abs(n) > bound:
                    continue
                for d, e in zip((v, w), ROOTS[1:]):
                    t = n - e * b * b
                    if t % d or t // d <= 0 or isqrt(t // d) ** 2 != t // d:
                        break
                else:
                    values.add(Q(n, b * b))
    tiny = set()
    for x in values:
        y2 = prod(x - e for e in ROOTS)
        assert square(y2)
        T = x, Q(isqrt(y2.numerator), isqrt(y2.denominator))
        if H(mul(8, T)) ** 3 < K * 2 ** (3 * 64):
            assert mul(6, T) is None
            tiny.add(x)
    assert len(values) == 28 and tiny == {-468, 792, 1296, 3564}
    print(
        "small-height abscissae",
        len(values),
        "torsion survivors",
        sorted(map(int, tiny)),
    )


if __name__ == "__main__":
    from data import T

    assert T == V
    initial()
    choices = two_descent()
    bezout()
    primitive(choices)
