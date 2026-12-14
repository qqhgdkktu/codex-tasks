"""Independent checks for the rational source of the Konavle covers.

Run with SageMath's Python from the repository root. Read only literal witness
lists and JSON from families/. For the direct initial and
odd-prime lift enumeration use independent/grid.py and independent/grid.cpp.
"""
import ast
import json
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path
from sage.all import EllipticCurve, GF, QQ, ZZ, PolynomialRing, proof
from sage.version import version

if not __debug__:
    raise SystemExit("Require Python assertions.")
proof.all(True)

E = EllipticCurve(QQ, [0, -24, 0, -1404, 0])
P, Q, R, T = [E(x, y) for x, y in [(-27, 27), (-26, 52), (-18, 108), (0, 0)]]
W = -P - Q + R
Z = E.zero()
N = 15382497255320355943694182090214307928114690027315865226240
CONTROLS = [
    # u, w, z, S, free vector of S before an optional T
    (QQ(1)/2, QQ(33)/4, QQ(81)/16, E(468, -9828), (0, -1, 1)),
    (QQ(2), QQ(48), QQ(20736), E(702, 18252), (-1, -1, 0)),
    (QQ(1), QQ(15), QQ(432), Z, (0, 0, 0)),
    (QQ(1)/5, QQ(177)/25, QQ(4666248)/390625, E(144, -1512), (-1, -1, -1)),
]


def psi(v):
    return (2704*v**8 - 8*v**7 + 37057*v**6 + 85798*v**5 + 47617*v**4
            + 17200*v**3 - 1184*v**2 - 2816*v + 256)


def check_polynomials():
    # b=1 in §§1-2,6-7 of Lasic and Claude, rStation 130, v2.
    ring = PolynomialRing(QQ, names=('u', 'x'))
    u, x = ring.gens()
    v = u*u
    f = 129*v**2 + 48*v + 48
    p, q, s, e = 4-v, 2+v, 4+5*v, 1+v+v**2
    n = 4-21*v-75*v**2-52*v**3
    g = 8+42*v+9*v**2-107*v**3-87*v**4
    assert p**2*n**4 + (24*u**3*q)**2*(9*g**2-s**2*e**2*f) == psi(v)*n**2
    assert not n.univariate_polynomial().roots(QQ)
    C = (u-1)**2*x**2 - (153*v+72)*x - 1404*(u+1)**2
    L = (51*u+24)*x + 936*(u+1)
    assert (2*(u-1)**2*x-153*v-72)**2 - 225*f == 4*(u-1)**2*C
    assert L**2-25*(u-1)**2*x*(x*x-24*x-1404) == -(25*x+624)*C
    # After adding T, substitute X'=-1404/X and Y'=1404Y/X^2.
    a = 1404*L + (u-1)*(-24*1404*x+936*x*x)
    b = 1404*L + (u-1)*(51*1404*x-936*x*x)
    assert a + u*b == -936*C
    assert -2808*(u+1)**2 + (2*(u-1)**2*x-306*v-144)*x == 2*C
    print("Final pair, source chart and torsion translate verified as polynomials.")


def chart(A):
    if A == Z:
        return QQ(1), QQ(15)
    x, y = A.xy()
    den = 5*y-51*x-936
    if not den:
        assert A == -W
        x1, y1 = (A+T).xy()
        u = -(5*y1+24*x1+936)/(5*y1-51*x1-936)
    else:
        u = (5*y+24*x+936)/den
    w = (2*(u-1)**2*x-153*u**2-72)/15
    assert w*w == 129*u**4+48*u**2+48
    return u, w


def check_degeneracy(u, w):
    v = u*u
    p, q, s, e = 4-v, 2+v, 4+5*v, 1+v+v**2
    if u == 1:
        assert (1-v)*(4+19*v+13*v**2)/(3*u**3*p*q) == 0
    elif u == 2:
        assert p*p/(12*u*q) == 0
    elif u == QQ(1)/2:
        h = 32-72*v-36*v**2-59*v**3
        assert (h-v*s*w)/(8*u*p*q) == 0
    else:
        assert u == QQ(1)/5
        n = 4-21*v-75*v**2-52*v**3
        g = 8+42*v+9*v**2-107*v**3-87*v**4
        assert (4-25*v)*q/(12*u*p) == 24*u**3*q*(3*g+s*e*w)/(p*n*n) == QQ(85)/132


def check_controls():
    assert W == E(-QQ(624)/25, QQ(8424)/125)
    assert chart(-W)[0] == QQ(1357)/4057 and psi(chart(-W)[0]**2) < 0
    assert 2*T == Z and T != Z
    assert (Q-R+T, -P-Q+T) == (E(-3, 63), E(-2, 52))
    bases = []
    triples = set()
    assert [row[3] for row in CONTROLS] == [R-Q, -P-Q, Z, -P-Q-R+T]
    for u, w, z, S, v in CONTROLS:
        for a, b, c in product((1, -1), repeat=3):
            U, W0, Z0 = a*u, b*w, c*z
            assert W0**2 == 129*U**4+48*U**2+48 and Z0**2 == psi(U*U)
            triples.add((U, W0, Z0))
        check_degeneracy(u, w)
        i, j, k = v
        assert S-i*P-j*Q-k*R in (Z, T)
        assert chart(S) == (u, w) and chart(W-S) == (u, -w)
        assert chart(S+T) == (-u, -w) and chart(W-S+T) == (-u, w)
        bases.extend([v, (-1-i, -1-j, 1-k)])
        if S != Z:
            x, y = S.xy()
            B = 5*y-51*x-936
            slope = 5*(1-u)*(3*x*x-48*x-1404) + (24+51*u)*2*y
            assert x in ZZ and y in ZZ
            assert slope == -w*B and B.valuation(2) <= 5
            assert (w*B).valuation(2) <= 5 and u.valuation(2) >= -1
        print(f"Centre {S}, u={u}, w={w}, z={z}, D={10+w.valuation(2)}.")
    assert len(triples) == 32 and len({(a, b) for a, b, c in triples}) == 16
    assert len({tuple(c % 55440 for c in v) for v in bases}) == 8
    print("All 32 signed central triples and eight distinct source classes checked.")
    for A, k in zip((P, Q, R), (2, 2, 3), strict=True):
        x, y = (4*A).xy()
        assert (x.valuation(2), y.valuation(2)) == (-2*k, -3*k)
    return sorted(bases)


def check_chords():
    # The formal addition formula and the abscissa increment in Section 5.
    ring = PolynomialRing(QQ, names=("t", "U", "L", "b"))
    t, U, L, b = ring.gens()
    s = L*t+b
    poly = t**3-24*t**2*s-1404*t*s**2-s
    assert poly.coefficient({t: 3}) == 1-24*L-1404*L**2
    assert poly.coefficient({t: 2}) == -(24+2808*L)*b
    for _, _, _, S, _ in CONTROLS:
        if S == Z:
            continue
        x, y = S.xy()
        # Clear t^2 (U-x*t^2)^2 from slope^2+24-2x-U/t^2.
        lhs = (U+y*t**3)**2+((24-2*x)*t**2-U)*(U-x*t**2)**2
        dx = t*(2*y*U+(3*x**2-48*x-1404)*U*t-x*(x**2+1404)*t**3)
        assert lhs-t**2*dx == U*(U-U**2+24*t**2*U+1404*t**4)
    print("Formal chord and finite-centre increment identities checked.")


def check_group():
    # A separate software check. The finite height-box proof uses none of
    # the approximate regulator or numerical height values returned here.
    assert E.discriminant() == 2**12 * 3**8 * 13**2 * 43
    assert E.rank(use_database=False, algorithm="pari", proof=True) == 3
    assert E.saturation([P, Q, R])[1] == 1
    assert E.torsion_subgroup().order() == 2
    lengths = []
    for A in [P, Q, R] + [A+B for A, B in combinations([P, Q, R], 2)]:
        x = (32*A)[0]
        lengths.append(int(max(abs(x.numerator()), 32*x.denominator())).bit_length())
    assert lengths == [3231, 1969, 1346, 3588, 4107, 2858]
    small = set()
    for b in range(1, isqrt(2**14//32)+1):
        for n in range(-2**14, 2**14+1):
            if gcd(n, b) != 1:
                continue
            y2 = n*(n*n-24*n*b**2-1404*b**4)
            if y2 >= 0 and isqrt(y2)**2 == y2:
                for s in (-1, 1):
                    small.add(E(QQ(n)/b**2, QQ(s*isqrt(y2))/b**3))
    span = {i*P+j*Q+k*R+l*T for i, j, k in product(range(-3, 4), repeat=3)
            for l in (0, 1)}
    assert len(small) == 115 and len({A[0] for A in small}) == 58
    assert small <= span
    print(f"Rank 3, saturation index 1, torsion order 2, lengths {lengths}.")
    print("All 115 points in the box are in the subgroup, including both signs.")


def literal(name, target):
    tree = ast.parse(Path("families", name + ".py").read_text())
    value, = [ast.literal_eval(node.value) for node in tree.body
              if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
              and node.targets[0].id == target]
    return value


def check_source_primes():
    # For each place check the normalized centre, independently of any
    # square-class or number-field input.
    controls = dict(zip((561, 769, 849, 4096), CONTROLS, strict=True))
    matching = literal("mask849", "PLACES")
    first = literal("odd_sieve", "WITNESSES")
    extra = literal("deeper_odd", "cases")
    checks = [(m, p, 55440) for p, _ in matching for m in controls]
    assert len(checks) == 52
    checks += [(m, p, N) for m in first for p, _ in first[m][2]]
    assert len(checks) == 85
    checks += [(m, p, N) for m, p, _, _, _ in extra]
    assert len(checks) == 91
    checks.append((849, 283, 77))
    for m, p, bound in checks:
        assert N % bound == 0 and ZZ(p).is_prime() and (5*E.discriminant()) % p
        C = E.change_ring(GF(p))
        assert all((bound*C(A)).is_zero() for A in (P, Q, R))
        u, _, _, S, _ = controls[m]
        x, y, z = C(S)
        a, b = 5*y+24*x+936*z, 5*y-51*x-936*z
        assert b and a/b == GF(p)(u)
    print("Source reduction verified for the 13 matching places, 33+6 rows and 283.")


def check_lifts(bases):
    witness = json.loads(Path("families/primes.json").read_text())
    first, ext = witness["initial"], witness["extension"]
    assert [q for q, _ in first] == [2, 2, 2, 3, 5, 7, 2, 3, 2, 11]
    assert [q for q, _ in ext] == [p for p in range(13, 140) if ZZ(p).is_prime()]
    assert sum(8*q**3 for q, _ in ext) == 162672472
    primes = [p for _, rows in first+ext for p in rows]
    assert len(primes) == len(set(primes)) == 736
    M = 1
    for phase in (first, ext):
        for q, rows in phase:
            M *= q
            for p in rows:
                assert ZZ(p).is_prime() and (5*E.discriminant()) % p
                C = E.change_ring(GF(p))
                assert all((M*C(A)).is_zero() for A in (P, Q, R))
        if phase is first:
            assert M == 110880
            M //= 2
    print("Good reduction and annihilation verified at all 736 initial and extension primes.")
    # Parse only the literal witness table. Do not execute the sieve implementation.
    steps = literal("dyadic", "steps")
    assert [q for q, _ in steps] == [4, 4, 4, 4, 4, 8]
    extra = {p for _, rows in steps for p in rows}
    assert len(extra) == 52 and extra & set(primes) == {859, 1321, 2777}
    for q, rows in steps:
        odd = [v for v in product(range(q), repeat=3) if any(i % 2 for i in v)]
        alive = {(v, w) for v in bases for w in odd}
        for p in rows:
            assert ZZ(p).is_prime() and (5*E.discriminant()) % p
            C = E.change_ring(GF(p))
            a, b, c = C(P), C(Q), C(R)
            ma, mb, mc = M*a, M*b, M*c
            assert all((q*A).is_zero() for A in (ma, mb, mc))
            base = {(i, j, k): i*a+j*b+k*c for i, j, k in bases}
            shift = {(i, j, k): i*ma+j*mb+k*mc for i, j, k in odd}
            for v, w in list(alive):
                # Use homogeneous linear forms and try both charts. Reject
                # only when some valid chart certifies a nonsquare unit.
                S = base[v]+shift[w]
                for X, Y, Z0 in (S, S+C(T)):
                    A = 5*Y + 24*X + 936*Z0
                    B = 5*Y - 51*X - 936*Z0
                    if B and not psi((A/B)**2).is_square():
                        alive.remove((v, w))
                        break
        assert not alive
        M *= 2
        print(f"Trial q={q}, excluded {len(odd)*len(bases)} odd shifts.")
    assert M == N and ZZ(M).valuation(2) == 10 and (M-2)**2-38 > 16*10**115
    print(f"N={N}. The initial and extension lift counts require the separate grid replay.")


if __name__ == "__main__":
    print(f"SageMath {version}")
    check_polynomials()
    check_group()
    check_chords()
    check_lifts(check_controls())
    check_source_primes()
