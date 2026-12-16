"""Compute local corrections by bounded rational reconstruction."""

from data import (
    HERE,
    P0,
    P1,
    L,
    Q,
    T,
    U,
    V,
    dE,
    disc,
    json,
    math,
    red,
    support,
    val,
    valuation,
)
from kummer import biq, dup, pair, primitive, theta

SUP = support


def ep(v):
    x, z = v
    a, b, c = 601, -4469256, 2857971600
    return (
        x**4 - 2 * b * x * x * z * z - 8 * c * x * z**3 + (b * b - 4 * a * c) * z**4,
        4 * z * (x**3 + a * x * x * z + b * x * z * z + c * z**3),
    )


def sequence(fun, A, p, steps=15, prec=600):
    n = p**prec
    Z = [a % n for a in A]
    seq = []
    assert math.gcd(n, *Z) == 1
    for _ in range(steps):
        val = [z % n for z in fun(Z)]
        e = valuation(math.gcd(n, *val), p)
        if e == 0:
            break
        assert p**e < n
        n //= p**e
        Z = [a // (p**e) for a in val]
        seq.append(e)
    return seq


entries = {
    "D0": primitive(theta(P0[0])),
    "D1": primitive(theta(P1[0])),
    "D0+D1": primitive(pair(P0, P1)),
    "D0-D1": primitive(pair(P0, (P1[0], -P1[1]))),
    "E": (0, 1),
}


def exact(fun, z, p, ell=False):
    d = valuation(dE if ell else disc, p)
    M = max(2, d if ell else d * d // 3)
    steps = 1
    while 3 * 4**steps <= d * M * M:
        steps += 1
    seq = sequence(fun, z, p, steps, steps * d + 1)
    assert all(0 < a <= d for a in seq)
    lo = sum([Q(e, 4 ** (i + 1)) for i, e in enumerate(seq)], Q(0))
    hi = lo + Q(d, 3 * 4**steps) if len(seq) == steps else lo
    assert hi - lo < Q(1, M * M)
    result = ((lo + hi) / 2).limit_denominator(M)
    assert lo <= result <= hi
    return result, seq, d, M


def calculate():
    output = {}
    for name, z in entries.items():
        fn = dup if name != "E" else ep
        n = math.gcd(*fn(z))
        logs = {}
        for p in SUP:
            e = valuation(n, p)
            n //= p**e
            if e:
                logs[p] = exact(fn, z, p, name == "E")
        assert n == 1
        output[name] = {p: str(v[0]) for p, v in logs.items()}
    return output


def verify():
    cur = calculate()
    expected = json.loads((HERE / "mu.json").read_text())
    assert {n: {str(p): u for p, u in z.items()} for n, z in cur.items()} == expected
    for name in ("D0", "D1", "D0+D1", "D0-D1"):
        assert math.gcd(*entries[name]) == 1
    B = biq(entries["D0"], entries["D1"])
    S, Tdiff = entries["D0+D1"], entries["D0-D1"]
    c = Q(B[0][0], S[0] * Tdiff[0])
    assert c.denominator == 1
    assert all(
        2 * B[i][j] == c * (S[i] * Tdiff[j] + Tdiff[i] * S[j])
        for i in range(4)
        for j in range(4)
    )
    n = math.gcd(*(B[i][j] * (1 + (i != j)) for i in range(4) for j in range(i, 4)))
    assert n == abs(c)
    z = {}
    for p in SUP:
        e = valuation(n, p)
        n //= p**e

        def mu(name, prime=p):
            return Q(cur[name].get(prime, 0))

        assert e == 2 * mu("D0") + 2 * mu("D1") - mu("D0+D1") - mu("D0-D1")
        if e:
            z[p] = e
    assert n == 1
    print("Exact corrections for five input points reproduced.")
    print("Bilinear check at all primes, including v_2, passed. Nonzero pair terms", z)
    print("Primes, disc valuations and maximum denominators")
    print(
        [
            (p, valuation(disc, p), max(2, valuation(disc, p) ** 2 // 3))
            for p in sorted(cur["D0"])
        ]
    )
    print(
        "Control point D1, mu_5(D1) =",
        cur["D1"].get(5, 0),
        "while mu_5(D0) =",
        cur["D0"][5],
    )
    print(
        "Control point D1, mu_7(D1) =",
        cur["D1"].get(7, 0),
        "while mu_7(D0) =",
        cur["D0"][7],
    )
    # At the boundary the direct reduction-to-O criterion need not hold.
    # This point is 199-adic, and no global square root is needed.
    for a in (199, 199**2):
        assert all(red(1 + t * a, 199) == 1 for t in T)
        assert val(V * a, 199) - val(2 * L, 199) == (0 if a == 199 else 1)
        assert exact(dup, theta(U + V * a), 199)[0] == Q(3, 2)
    print("Local boundary control at 199: equality and positive margin checked.")


if __name__ == "__main__":
    verify()
