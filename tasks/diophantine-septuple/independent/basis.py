"""Cross-check the arithmetic of the Konavle height and saturation argument."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt

# Shift X = z + 8 to put the curve in short form y² = z³ - 1596z - 12256.
POINTS = [(F(z), F(y)) for z, y in [(-35, 27), (-34, 52), (-26, 108), (-8, 0)]]


def local_classes(a, b):
    # Work with both primitive squared coordinates modulo 256, without
    # scaling one coordinate to 1. Negative d on the second curve are
    # excluded by the real place (see families/README.md).
    squares = {i*i % 256 for i in range(256)}
    primes = [d for d in range(2, abs(b)+1) if b % d == 0
              and all(d % r for r in range(2, isqrt(d)+1))]
    choices = [[1, -1] if b < 0 else [1]] + [[1, p] for p in primes]
    classes = []
    for factors in product(*choices):
        d = 1
        for f in factors:
            d *= f
        if any((d*u*u + a*u*v + (b//d)*v*v) % 256 in squares
               for u, v in product(squares, repeat=2) if (u | v) & 1):
            classes.append(d)
    return sorted(classes)


def add(u, v):
    if u is None:
        return v
    if v is None:
        return u
    z, y = u
    w, t = v
    if z == w and y == -t:
        return None
    slope = (t-y)/(w-z) if z != w else (3*z*z-1596)/(2*y)
    h = slope*slope-z-w
    k = (w-h)*slope-t
    assert k**2 == h**3-1596*h-12256
    return h, k


def multiple(u, k):
    if k < 0:
        return multiple((u[0], -u[1]), -k)
    result = None
    for _ in range(k):
        result = add(result, u)
    return result


def compose(coefficients):
    result = None
    for u, k in zip(POINTS, coefficients, strict=True):
        result = add(result, multiple(u, k))
    return result


def bits(point):
    # Five x-only duplications, without the ordinate.
    x = point[0]+8
    for _ in range(5):
        x = (x*x+1404)**2/(4*x*(x*x-24*x-1404))
    return max(abs(x.numerator), 32*x.denominator).bit_length()


def check_height():
    # Directly enumerate all residues modulo the four prime powers.
    for p, k in [(2, 7), (3, 7), (13, 3), (43, 2)]:
        m = p**k
        assert not any((s*s+1404)**2 % m == 0 and 4*s*(s*s-24*s-1404) % m == 0
                       for s in range(m))
    assert 2**6 * 3**6 * 13**2 * 43 < 2**30
    diagonal = [bits(g) for g in POINTS[:3]]
    radii = [0, 0, 0]
    for i, j in combinations(range(3), 2):
        delta = bits(add(POINTS[i], POINTS[j]))-diagonal[i]-diagonal[j]
        # The bit-length error interval is [-11,+10]. Polarization
        # subtracts two such intervals, giving [-31,+32].
        radius = max(abs(delta-31), abs(delta+32))
        radii[i] += radius
        radii[j] += radius
    low = min(2*(k-11)-r for k, r in zip(diagonal, radii))
    high = max(2*(k+10)+r for k, r in zip(diagonal, radii))
    assert (low, high) == (1681, 8626)
    print(f'Bit lengths {diagonal}, radii {radii}, Gram bounds [{low}/2048, {high}/2048].')


def check_box():
    affine = set()
    bound = 2**14
    for b in range(1, isqrt(bound//32)+1):
        for x in range(-bound, bound+1):
            if gcd(b, x) != 1:
                continue
            z = x-8*b*b
            y2 = z**3-1596*z*b**4-12256*b**6
            if y2 >= 0 and isqrt(y2)**2 == y2:
                for sign in (-1, 1):
                    affine.add((F(z, b*b), F(sign*isqrt(y2), b**3)))
    assert len(affine) == 115 and len({z for z, _ in affine}) == 58
    generated = {compose((*v, t)) for v in product(range(-3, 4), repeat=3) for t in (0, 1)}
    assert affine <= generated
    print('All 115 affine points (58 abscissas) occur with coefficients at most 3 in magnitude.')


def chart(s):
    if s is None:
        return F(1)
    z, y = s
    x = z+8
    d = 5*y-51*x-936
    n = 5*y+24*x+936
    if not d:
        assert not n
        return -chart(add(s, POINTS[3]))
    return n/d


def check_boundary():
    cases = {
        (-1, -1, -1): F(-1, 5), (-1, -1, 0): 2, (-1, -1, 1): 1,
        (-1, 0, 0): F(1, 2), (0, -1, 1): F(1, 2), (0, 0, 0): 1,
        (0, 0, 1): 2, (0, 0, 2): F(-1, 5),
    }
    for v, u in cases.items():
        assert chart(compose((*v, 0))) == u
        assert chart(compose((*v, 1))) == -u
    print('Checked eight parameter values and eight torsion translates.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions.')
    assert local_classes(-24, -1404) == [-39, -26, -3, -2, 1, 6, 13, 78]
    assert local_classes(48, 6192) == [1, 3, 43, 129]
    print('Local upper lists matched both descent models.')
    check_height()
    check_box()
    check_boundary()
