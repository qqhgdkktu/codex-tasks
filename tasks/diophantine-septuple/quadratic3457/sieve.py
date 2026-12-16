"""Small elliptic sieve sufficient for all correction and tangent conditions.

The anchor group calculation is replayed in anchors.py.
"""

from data import (
    INDEX,
    L,
    Q,
    T,
    V,
    W,
    combinations,
    dE,
    packet,
    prime,
    red,
    support,
    val,
    valuation,
)

P = (0, 53460)
S = (1296, 15876)
A, B, C = 601, -4469256, 2857971600
assert all(y * y == x**3 + A * x * x + B * x + C for x, y in (P, S))


def add(L, R, p=None):
    if L is None:
        return R
    if R is None:
        return L
    x, y = L
    w, z = R
    if x == w:
        if ((y + z) % p if p else y + z) == 0:
            return None
        assert y == z
        u, v = 3 * x * x + 2 * A * x + B, 2 * y
    else:
        u, v = z - y, w - x
    slope = u * pow(v, -1, p) % p if p else Q(u, v)
    t = slope * slope - A - x - w
    r = slope * (x - t) - y
    return (t % p, r % p) if p else (t, r)


def mul(n, X, p=None):
    R = None
    for bit in bin(n)[2:]:
        R = add(R, R, p)
        if bit == "1":
            R = add(R, X, p)
    return R


def point(Z, p):
    return tuple(red(t, p) for t in Z)


def fiber(p, r):
    assert prime(p) and p > 2 and r > 0 and dE % p and 1485 % p
    a, b = point(P, p), point(S, p)
    assert mul(r, a, p) is None and mul(3, b, p) is None
    d = mul(INDEX, a, p)
    outer = [d, add(d, b, p), add(d, mul(2, b, p), p)]

    def test(Q1):
        for Q2 in outer:
            if Q1 is not None and Q2 is not None:
                c = 1485**2 + Q1[0] * Q2[0]
            elif Q1 is not None:
                c = Q1[0]
            elif Q2 is not None:
                c = Q2[0]
            else:
                c = 1
            if pow(c, (p - 1) // 2, p) == p - 1:
                return False
        return True

    return a, b, test


def sieve(rows=packet["sieve"]):
    assert mul(3, S) is None
    d = mul(INDEX, P)
    orbit = [add(d, mul(j, S))[0] / 1485 for j in range(3)]
    assert orbit == ([T[0], T[3], T[5]] if INDEX == 5 else [T[0], T[5], T[3]])
    pairs = {(i, j) for i in range(1, 12, 2) for j in range(3)}
    for p, r in (
        [(937 if INDEX == 11 else 211, 12)]
        if INDEX in (3, 9, 11)
        else [
            (13, 6),
            (17, 4),
            (19, 12),
            (23, 12),
            (73, 12),
            (103, 4),
            (199, 3),
            (211, 12),
            (337, 6),
        ]
    ):
        a, b, test = fiber(p, r)
        pairs = {(i, j) for i, j in pairs if test(add(mul(i, a, p), mul(j, b, p), p))}
    assert pairs == {(1, 0), (11, 0)}
    M = 12
    tests = 0
    for index, row in sorted(rows.items(), key=lambda z: int(z[0])):
        q, n, *w = row
        assert prime(q) and 2 * n == len(w)
        surviving = set(range(1, q))
        for p, r in zip(w[::2], w[1::2]):
            assert M * q % r == 0
            a, b, test = fiber(p, r)
            assert test(a)
            step = mul(M % r, a, p)
            surviving = {k for k in surviving if test(add(a, mul(k, step, p), p))}
            tests += 1
        assert not surviving, (index, q, surviving)
        M *= q
    print(
        (
            "Elliptic sieve rows and tests (excluding one seed test):"
            if INDEX in (3, 9, 11)
            else "Elliptic sieve rows and tests (excluding the 9 seed tests):"
        ),
        len(rows),
        tests,
    )
    print("m = 1 mod", M)
    return M


def verify_local(M):
    periods = {int(k): v for k, v in packet["periods"].items()}
    assert set(periods) == {p for p in support + [83] if 13 <= p <= 130468}
    depths = {}
    for p in sorted(support + [83]):
        if p > 130468:
            # At any multiple root both square tests would have to vanish
            # modulo p^2, whereas their difference has exact valuation 1.
            assert (
                V % p
                and L % p
                and all(t.numerator % p and t.denominator % p for t in T[:5])
            )
            clashes = [
                (i, j) for i, j in combinations(range(5), 2) if (W[i] - W[j]) % p == 0
            ]
            assert len(clashes) == 1
            i, j = clashes[0]
            assert val(T[i] - T[j], p) == 1
            # Independent test using a third radicand with nonsquare reduction.
            neg = [
                k
                for k, t in enumerate(T[:5])
                if pow(red(1 - t / T[i], p), (p - 1) // 2, p) == p - 1
            ]
            assert neg
            print("Excluded node", p, (i, j), "nonsquare witnesses", neg)
            continue
        if p < 13:
            r = {2: 3, 3: 12, 5: 2, 7: 6, 11: 4}[p]
            x, y = mul(r, P)
            s = val(-x / y, p)
            assert s >= 1 and (val(x, p), val(y, p)) == (-2 * s, -3 * s)
        else:
            r, s = periods[p], 1
            assert mul(r, point(P, p), p) is None
        assert M % r == 0
        e = s + valuation(M // r, p)
        a = min(
            valuation(B, p) + 2 * e,
            valuation(2 * C, p) + 4 * e,
            valuation(106920, p) + e,
        ) - valuation(1485, p)
        assert a >= 1
        assert all(val(t, p) + a >= 1 for t in T[:5])
        if p == 2:
            assert all(val(t, p) + a >= 3 for t in T[:5])
        assert valuation(V, p) + a > valuation(2 * L, p), (p, a)
        depths[p] = (r, e, a, valuation(V, p) + a - valuation(2 * L, p))
    assert depths[83][2] >= 3
    assert len(depths) == 52
    print(
        "Small-prime checks including 83:",
        len(depths),
        "minimum strict margin:",
        min(d[3] for d in depths.values()),
    )
    print("p r depth v(x)>= margin at support of V and the good prime 83")
    for p, z in depths.items():
        if V % p == 0 or p == 83:
            print(p, *z)
    return depths


if __name__ == "__main__":
    assert len(packet["sieve"]) == 49
    assert sum(row[1] for row in packet["sieve"].values()) == 110
    verify_local(sieve())
    # Without a witness for k=1, the first lift 12 -> 24 cannot be made.
    try:
        sieve({"0": [2, 0]})
    except AssertionError as error:
        assert error.args == (("0", 2, {1}),)
        print("Negative control: missing first sieve witness rejected.")
    else:
        raise AssertionError("The empty lift was accepted")
