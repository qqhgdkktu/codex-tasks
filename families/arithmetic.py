"""Exact arithmetic for the Konavle source curve, Python 3.10+.

See README.md for the argument. Finite checks are separated from the
standard results on 2-isogeny descent and canonical heights used there.
"""
from fractions import Fraction
from itertools import product
from math import gcd, isqrt

P = (-27, 27)
Q = (-26, 52)
R = (-18, 108)
T = (0, 0)
BASIS = (P, Q, R)
BOUNDARY = (
    (-1, -1, -1), (-1, -1, 0), (-1, -1, 1), (-1, 0, 0),
    (0, -1, 1), (0, 0, 0), (0, 0, 1), (0, 0, 2),
)
PSI = (2704, -8, 37057, 85798, 47617, 17200, -1184, -2816, 256)


def psi(t):
    out = 0
    for coeff in PSI:
        out = out * t + coeff
    return out


def rhs(x):
    return x * (x * x - 24 * x - 1404)


def add(A, B, p=None):
    """Group law on E(Q), or on E(F_p) with reduced inputs. None is O."""
    if A is None:
        return B
    if B is None:
        return A
    x, y = A
    z, w = B
    if x == z:
        if ((y + w) % p if p else y + w) == 0:
            return None
        a, b = 3*x*x - 48*x - 1404, 2*y
    else:
        a, b = y - w, x - z
    m = a * pow(b, -1, p) % p if p else Fraction(a, b)
    v = m*m + 24 - x - z
    u = m*(x - v) - y
    return (v % p, u % p) if p else (v, u)


def mul(A, n, p=None):
    if n < 0:
        if A is None:
            return None
        A = (A[0], -A[1] % p if p else -A[1])
        n = -n
    result = None
    while n:
        if n & 1:
            result = add(result, A, p)
        n //= 2
        if n:
            A = add(A, A, p)
    return result


def linear(coeffs, p=None):
    result = None
    for (x, y), n in zip(BASIS, coeffs, strict=True):
        point = (x % p, y % p) if p else (x, y)
        result = add(result, mul(point, n, p), p)
    return result


def chart(A, p=None):
    """Numerator and denominator of u. Use the other chart at its base point."""
    if A is None:
        return 1, 1
    x, y = A
    a, b = 5*y + 24*x + 936, 5*y - 51*x - 936
    if p:
        a, b = a % p, b % p
    if a == b == 0:
        # u(A) = -u(A + T). A second indeterminacy modulo p is harmless.
        B = add(A, T, p)
        if B is None:
            return -1, 1
        x, y = B
        a, b = -(5*y + 24*x + 936), 5*y - 51*x - 936
    return (a % p, b % p) if p else (a, b)


def passes(A, p):
    """A nonsquare unit rules out a rational square. Keep all uncertain cases."""
    a, b = chart(A, p)
    if not b:
        return True
    t = pow(a * pow(b, -1, p), 2, p)
    f = 0
    for coeff in PSI:
        f = (f*t + coeff) % p
    return pow(f, (p-1)//2, p) != p-1


def check_identities():
    # A polynomial of degree <= 14 in t = u^2. No division at chart poles.
    for t in range(15):
        p, q, s = 4-t, 2+t, 4+5*t
        e = 1+t+t*t
        n = 4-21*t-75*t**2-52*t**3
        g = 8+42*t+9*t**2-107*t**3-87*t**4
        F = 129*t*t+48*t+48
        assert p*p*n**4 + (24*q)**2*t**3*(9*g*g-s*s*e*e*F) == psi(t)*n*n
        assert (153*t+72)**2 - 225*F == -5616*(t-1)**2

    # Bidegrees at most (2,3) in (u,x). C=0 is the quadratic for X.
    for u, x in product(range(3), range(4)):
        C = (u-1)**2*x*x - (153*u*u+72)*x - 1404*(u+1)**2
        L = (51*u+24)*x + 936*(u+1)
        assert L**2 - 25*(u-1)**2*rhs(x) == -(25*x+624)*C
        # (u - 1) X^2 (A' + u B') after substituting 5Y = L/(u-1).
        assert (1404*(1+u)*L + (u-1)*((-33696+71604*u)*x
                + 936*(1-u)*x*x)) == -936*C

    # The eight actual small classes and their torsion translates.
    us = set()
    for v in BOUNDARY:
        A = linear(v)
        a, b = chart(A)
        c, d = chart(add(A, T))
        u = Fraction(a, b)
        assert u == -Fraction(c, d)
        us.add(abs(u))
        f = psi(u*u)
        assert all(isqrt(k)**2 == k for k in (f.numerator, f.denominator))
    assert us == {1, 2, Fraction(1, 2), Fraction(1, 5)}
    print("Source identities and 16 boundary points checked.")


def local_classes(a, b):
    """Necessary local solubility for a squareclass on y²=x³+a x²+b x."""
    m = 256
    squares = {j*j % m for j in range(m)}
    # Either primitive coordinate is odd and can be scaled to 1.
    pairs = [(j, 1) for j in range(m)] + [(1, j) for j in range(0, m, 2)]
    out = set()
    for d in range(-abs(b), abs(b)+1):
        if not d or b % d or any(d % (j*j) == 0 for j in range(2, isqrt(abs(d))+1)):
            continue
        if d < 0 and b > 0 and a*a < 4*b:
            continue
        if any((d*u**4 + a*u*u*v*v + (b//d)*v**4) % m in squares for u, v in pairs):
            out.add(d)
    return out


def duplication_bound():
    # Only p = 2,3,13,43 can divide the common factor (see README).
    c = 1
    for p, limit in ((2, 6), (3, 6), (13, 2), (43, 1)):
        roots = [0]
        m = 1
        for _ in range(limit+1):
            roots = [z for r in roots for j in range(p) if
                     ((z := r + j*m)**2 + 1404)**2 % (m*p) == 0 and
                     (4*rhs(z)) % (m*p) == 0]
            m *= p
        assert not roots
        c *= p**limit
    assert c < 2**30
    assert max(1405**2, 32*4*1429) < 2**30


def height_interval(A):
    """Integer bounds for 4^5 times the canonical height in bits (full x)."""
    for _ in range(5):
        A = add(A, A)
    x = A[0]
    h = max(abs(x.numerator), 32*x.denominator).bit_length()
    return h-11, h+10


def gram_bounds():
    diagonal = [height_interval(A) for A in BASIS]
    rows = [0, 0, 0]
    for i, j in ((0, 1), (0, 2), (1, 2)):
        lo, hi = height_interval(add(BASIS[i], BASIS[j]))
        dlo = lo - diagonal[i][1] - diagonal[j][1]
        dhi = hi - diagonal[i][0] - diagonal[j][0]
        radius = max(abs(dlo), abs(dhi))
        rows[i] += radius
        rows[j] += radius
    # Intervals use units 1 / (2 * 4^5) for each row.
    lo = min(2*d[0]-r for d, r in zip(diagonal, rows))
    hi = max(2*d[1]+r for d, r in zip(diagonal, rows))
    assert lo >= 4**5 and hi <= 9*4**5
    print(f"Gram eigenvalues in [{lo}/2048, {hi}/2048].")


def small_points():
    # Include the 2-torsion translate and use both signs automatically via x.
    known = set()
    for v in product(range(-4, 5), repeat=3):
        A = linear(v)
        for B in (A, add(A, T)):
            if B is not None:
                known.add(B[0])
    count = 0
    bound = 2**14
    for b in range(1, isqrt(bound//32)+1):
        d = b*b
        for n in range(-bound, bound+1):
            y2 = n*(n*n - 24*n*d - 1404*d*d)
            if y2 >= 0 and isqrt(y2)**2 == y2 and gcd(n, b) == 1:
                assert Fraction(n, d) in known
                count += 1
    assert count == 58
    print(f"All {count} small affine x-coordinates belong to the subgroup.")


def check_basis():
    assert all(y*y == rhs(x) for x, y in (*BASIS, T))
    assert add(T, T) is None
    assert local_classes(-24, -1404) == {-39, -26, -3, -2, 1, 6, 13, 78}
    assert local_classes(48, 6192) == {1, 3, 43, 129}
    print("2-isogeny descent: at most 8 and 4 squareclasses.")
    duplication_bound()
    gram_bounds()
    small_points()
