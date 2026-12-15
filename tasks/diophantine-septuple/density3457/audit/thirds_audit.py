"""Finite witnesses for the Galois action on the nine points above P under [3].

The two primes split in Q(zeta_3). Over this latter field use an affine
basis in which rational S is the first vector of E[3]. The transformations
are (x,y) -> (x+t*y+a,y+b) over F_3. This script checks the inputs for
t != 0 at 13 and t = 0, b != 0 at 139, plus the abstract finite group count.
Python 3.10+ without optimization. No dependencies or files.
"""
from itertools import product

if not __debug__:
    raise SystemExit("Assertions required")


def first_prime():
    order = 1 + sum((y*y - (x+2673)*(x-972)*(x-1100)) % 13 == 0
                    for x, y in product(range(13), repeat=2))
    assert order == 12 and order % 9
    print("order at 13", order)


p = 139
assert all(p % q for q in range(2, 12))
assert all((u**3+14*u**2+10*u+67) % p for u in range(p))


class F(tuple):
    """F_139[u]/(u^3+14u^2+10u+67), least significant coefficient first."""

    def __new__(cls, a):
        if isinstance(a, int):
            a = (a, 0, 0)
        return tuple.__new__(cls, (v % p for v in a))

    def __add__(self, other):
        return F(x+y for x, y in zip(self, F(other)))

    __radd__ = __add__

    def __neg__(self):
        return F(-v for v in self)

    def __sub__(self, other):
        return self + (-F(other))

    def __mul__(self, other):
        q = [0]*5
        for i, x in enumerate(self):
            for j, y in enumerate(F(other)):
                q[i+j] += x*y
        for i in (4, 3):
            for j, c in enumerate((67, 10, 14)):
                q[i-3+j] -= q[i]*c
        return F(q[:3])

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        a, b = F(1), self
        while n:
            if n & 1:
                a = a*b
            b = b*b
            n //= 2
        return a

    def __truediv__(self, other):
        v = F(other)**(p**3-2)
        assert v*other == F(1)
        return self*v


def point(x, y):
    x, y = F(x), F(y)
    assert y*y == (x+2673)*(x-972)*(x-1100)
    return x, y


def add(Q, R):
    if Q is None:
        return R
    if R is None:
        return Q
    x, y = Q
    z, t = R
    if x == z:
        if y == -t:
            return None
        m = (3*x*x+1202*x-4469256)/(2*y)
    else:
        m = (t-y)/(z-x)
    w = m*m-601-x-z
    return point(w, m*(x-w)-y)


def second_prime():
    Q = point((0, 1, 0), (55, 75, 97))
    R = point(0, 53460)
    S = point(1296, 15876)
    assert add(Q, add(Q, Q)) == R
    A = point(Q[0]**p, Q[1]**p)
    T = add(A, point(Q[0], -Q[1]))
    assert T == point(136, 112) and S == point(45, 30)
    assert S[0] != T[0] and add(T, add(T, T)) is None and add(S, add(S, S)) is None
    print("139: 3Q", R, "Frob(Q) - Q", T, "S", S)


def group_check():
    triples = set(product(range(3), repeat=3))

    def compose(g, h):
        t, a, b = g
        s, c, d = h
        return (t+s) % 3, (a+c+t*d) % 3, (b+d) % 3

    for u in triples:
        if not u[0]:
            continue
        for v in triples:
            if v[0] or not v[2]:
                continue
            subgroup = {(0, 0, 0)}
            while True:
                more = {compose(x, y) for x in subgroup for y in (u, v)}
                if more <= subgroup:
                    break
                subgroup |= more
            assert subgroup == triples
    passing = [(t, a, b) for t, a, b in triples if any(
        ((x+t*y+a) % 3, (y+b) % 3) == (x, y)
        for x, y in product(range(3), repeat=2))]
    assert len(passing) == 7
    print("fixed-point elements", len(passing), "of", len(triples))


if __name__ == "__main__":
    first_prime()
    second_prime()
    group_check()
