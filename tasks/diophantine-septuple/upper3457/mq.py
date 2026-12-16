"""Successive quadratic extensions by integral radicands. One common denominator."""

from gmpy2 import mpz, gcd, divexact, isqrt, is_square, lcm


def add(x, y):
    return [a + b for a, b in zip(x, y, strict=True)]


def sub(x, y):
    return [a - b for a, b in zip(x, y, strict=True)]


def scale(x, t):
    return [a * t for a in x]


def quo(x, t):
    return [divexact(a, t) for a in x]


def red(x, d):
    t = gcd(d, *x)
    return (x, d) if t == 1 else (quo(x, t), divexact(d, t))


def join(a, b):
    x, d = a
    y, e = b
    t = gcd(d, e)
    return scale(x, divexact(e, t)) + scale(y, divexact(d, t)), d * divexact(e, t)


def integral(x):
    """Clear denominators by a rational square and remove common rational squares."""
    n = lcm(*(mpz(t.denominator()) for t in x))
    g = [mpz(t.numerator()) * divexact(n, mpz(t.denominator())) for t in x]
    k = gcd(*g)
    k0 = n * k
    if is_square(k0):
        return quo(g, k)
    r = gcd(n, k)
    n = divexact(n, r)
    return scale(quo(g, r), n)


class Tower:
    def __init__(self, d, rad):
        self.d = mpz(d)
        self.rad = [[self.d]]
        for x in rad:
            v = list(x)
            assert all(t == mpz(t) for t in v) and len(v) <= 2 ** len(self.rad)
            self.rad.append(list(map(mpz, v)))

    def plus(self, r):
        assert len(r) == (1 << len(self.rad))
        self.rad.append(r)

    def mulrad(self, x):
        r = self.rad[len(x).bit_length() - 1]
        if len(r) == 1:
            return scale(x, r[0])
        if len(r) == 2:
            a, b = r
            t = self.d * b
            z = x[:]
            for j in range(0, len(x), 2):
                z[j] = a * x[j] + t * x[j + 1]
                z[j + 1] = b * x[j] + a * x[j + 1]
            return z
        return (
            self.mul(x[: len(r)], r)
            if len(x) == len(r)
            else sum(
                (self.mul(x[i : i + len(r)], r) for i in range(0, len(x), len(r))), []
            )
        )

    def mul(self, x, y):
        if len(x) == 1:
            return [x[0] * y[0]]
        n = len(x) // 2
        a, b = x[:n], x[n:]
        c, d = y[:n], y[n:]
        f = self.mul(a, c)
        g = self.mul(b, d)
        h = sub(sub(self.mul(add(a, b), add(c, d)), f), g)
        return add(f, self.mulrad(g)) + h

    def sq(self, x):
        if len(x) == 1:
            return [x[0] * x[0]]
        n = len(x) // 2
        a, b = x[:n], x[n:]
        return add(self.sq(a), self.mulrad(self.sq(b))) + scale(self.mul(a, b), 2)

    def norm(self, x):
        n = len(x) // 2
        return sub(self.sq(x[:n]), self.mulrad(self.sq(x[n:])))

    def ratio(self, x, y):
        # x/y by recursive rationalization. Cancel common content at each step.
        t = gcd(*x, *y)
        if t != 1:
            x, y = quo(x, t), quo(y, t)
        if len(x) == 1:
            if y[0] < 0:
                return [-x[0]], -y[0]
            assert y[0]
            return x, y[0]
        n = len(x) // 2
        if not any(y[n:]):
            return join(self.ratio(x[:n], y[:n]), self.ratio(x[n:], y[:n]))
        z = self.mul(x, y[:n] + scale(y[n:], -1))
        v = self.norm(y)
        return join(self.ratio(z[:n], v), self.ratio(z[n:], v))

    def sqrt(self, x, d=mpz(1)):
        if not any(x):
            return x, mpz(1)
        if len(x) == 1:
            if x[0] < 0 or not is_square(x[0]) or not is_square(d):
                return None
            return [isqrt(x[0])], isqrt(d)
        n = len(x) // 2
        a, b = x[:n], x[n:]
        if not any(b):
            w = self.sqrt(a, d)
            if w:
                return w[0] + b, w[1]
            r = self.rad[n.bit_length() - 1]
            A, B = self.ratio(a, r + [0] * (n - len(r)))
            w = self.sqrt(*red(A, d * B))
            return (b + w[0], w[1]) if w else None
        c = self.sqrt(self.norm(x))
        if not c:
            return None
        t, h = c
        for sign in [1, -1]:
            aa, dd = red(add(scale(a, h), scale(t, sign)), 2 * d * h)
            w = self.sqrt(aa, dd)
            if w:
                u, v = w
                q, k = self.ratio(b, u)
                return join((u, v), red(scale(q, v), 2 * k * d))
        return None
