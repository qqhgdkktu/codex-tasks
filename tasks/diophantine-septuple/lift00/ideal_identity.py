"""Symbolic verification of the valuation identity and an independent nonsquare test."""

from itertools import product

from exact import decode, read, task

if not __debug__:
    raise SystemExit("Enable assertions.")


# Linear forms in m, t, q, z. m and z are arbitrary, while t and q are nonnegative.
def add(*xs):
    return tuple(map(sum, zip(*xs)))


def neg(x):
    return tuple(-i for i in x)


def sub(a, b):
    return add(a, neg(b))


def double(x):
    return add(x, x)


def least(a, b):
    # Every comparison here is decided on the full cone, including the boundary.
    assert a[0] == b[0] and a[3] == b[3]
    if a[1] <= b[1] and a[2] <= b[2]:
        return a
    assert b[1] <= a[1] and b[2] <= a[2]
    return b


def greatest(a, b):
    return neg(least(neg(a), neg(b)))


def identity():
    O = (0, 0, 0, 0)
    m = (1, 0, 0, 0)
    t = (0, 1, 0, 0)
    q = (0, 0, 1, 0)
    z = (0, 0, 0, 1)
    n = add(double(m), double(t), q)
    for u, v in [(m, add(m, t)), (add(m, t), m)]:
        xx = [u, sub(n, u)]
        yy = [v, sub(n, v)]
        A = [sub(least(x, v), m) for x in xx]
        B = [sub(least(y, u), m) for y in yy]
        assert add(*A) == sub(v, m) and add(*B) == sub(u, m)
        total = O
        for i, j in product(range(2), repeat=2):
            x, y = xx[i], yy[j]
            other = add(z, n, neg(x), neg(y))
            C = sub(least(z, other), m)
            D = least(sub(x, u), sub(y, v))
            assert D == (q if i == j == 1 else O)
            assert add(m, A[i], B[j], C, D) == z
            total = add(total, greatest(O, sub(add(x, y), n)))
        assert total == sub(n, double(m))
        # Here z stands for the independent variable v(tau).
        assert sub(sub(add(n, double(z)), total), double(double(m))) == double(
            sub(z, m)
        )
    print(
        "Both valuation cones, all eight cells and all three projected ideals verified symbolically."
    )


def nonsquare():
    V = decode(read(task / "ideals3457/octic.json")[0]["0"])
    t = decode(read(task / "ideals3457/corrected.json")["0-0-0"][0])
    x = (V * t.put(8)).norm().norm().norm()
    a, b = x.n[0], x.q
    assert a and b
    v = 0
    while not a % 5:
        v += 1
        a //= 5
    while not b % 5:
        v -= 1
        b //= 5
    assert v == 542 and a * pow(b, -1, 5) % 5 == 3
    print("N(M0/Q)(W0) has valuation 542 at 5 and residue unit 3. W0 is nonsquare.")


if __name__ == "__main__":
    identity()
    nonsquare()
