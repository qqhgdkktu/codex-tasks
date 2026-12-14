"""Recompute the finite arithmetic for the Konavle 561 obstruction in Sage.

Run with Sage's Python and an adjacent certificate.json. The two curves, their
coefficients and local witnesses are the inputs. No stored symbol values or
Hilbert-symbol routines are used. The descent from a rational specialization
and the divisor and reciprocity arguments are separate mathematical steps.
"""
import json
from pathlib import Path

from sage.all import (
    AA, QQ, Infinity, NumberField, PolynomialRing, RealIntervalField, matrix,
)
from sage.version import version

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

data = json.loads(Path(__file__).with_name("certificate.json").read_bytes())
R = PolynomialRing(QQ, "t")
K = NumberField(R(list(map(QQ, data["K"]))), "theta")


def elt(coeff):
    return K(list(map(QQ, coeff)))


beta = elt(data["beta"])
psi = R(data["Psi"])
assert psi.list() == [256, -2816, -1184, 17200, 47617, 85798, 37057, -8, 2704]
assert K.degree() == 8 and K.signature() == (4, 2)
assert psi.is_irreducible() and psi(beta) == 0
row = data["quartic"]
assert (row["mask"], row["word"], row["code"]) == (561, 32, 12)
assert sum(2**j for j in row["correction_bits"]) == 3904
c, A, k = (R(list(map(QQ, row[s])))(beta) for s in ("X4", "X2Y2", "Y4"))
B = c*k
D, H = K(1)/4-beta, 3*(129*beta**2 + 48*beta + 48)
a, lam = 8*D, -6*(beta+2)
assert A == a*lam and B == 16*D**2*H
assert A**2 - 4*B == -39*(24*beta*D)**2 != 0
assert K.ideal(c) == K.ideal(1) and c.norm() == 1 and not any(z.is_square() for z in (H, c, k, H*c))
print("SageMath", version, "  Konavle 561, word 32, N(c) =", c.norm())

# Rebuild the conic points and tangent planes from the two norm equations.
d, h, b0, b1, x0, y0, x1, y1 = (
    elt(data["aux"][s]) for s in ("d", "h", "b0", "b1", "X0", "Y0", "X1", "Y1")
)
alpha, m = b0 - lam*b1, H*b1 - lam*b0
assert b0**2 - H*b1**2 == d*h**2 != 0
assert x0**2 - d*y0**2 == -a*b1 != 0
assert x1**2 + 39*d*y1**2 == alpha*d != 0
v0, v1 = y0/h, y1/(3*beta*h)
u0, u1 = (x0-b0*v0)/b1, (x1-m*v1)/alpha
g0 = (x0, b0*u0 + H*b1*v0, a)
g1 = (x1, m*u1 + H*alpha*v1, -d)
assert g0[0]*u0 + g0[1]*v0 == -a and g1[0]*u1 + g1[1]*v1 == d
r0, r1 = map(elt, data["scales"])
assert r0*r1
s = PolynomialRing(K, "s").gen()
pencil = matrix([
    [b0-s*b1, H*b1-s*b0, 0, 0], [H*b1-s*b0, H*(b0-s*b1), 0, 0],
    [0, 0, -d, 0], [0, 0, 0, A-a*s],
])
assert pencil.det() == -d**2*h**2*(H-s**2)*(A-a*s)


def chart(t):
    """Return Z squared, the part of the first tangent independent of Z,
    and the second tangent, before scaling."""
    W = alpha*(1+H*t*t) + 2*m*t
    r = 2*(g1[0]+g1[1]*t)
    U, V = u1*W-r, v1*W-r*t
    assert alpha*(U*U+H*V*V) + 2*m*U*V == d*W*W
    q = -(b1*(U*U+H*V*V)+2*b0*U*V)/a
    ell1 = g1[0]*U + g1[1]*V + g1[2]*W
    assert ell1 == -r**2/2
    ell0 = g0[0]*U + g0[1]*V
    assert b0*(U*U+H*V*V) + 2*H*b1*U*V - d*W*W + A*q == 0
    assert (d*h*W*(U*U-H*V*V))**2 == d*W*W*((d*W**2-A*q)**2 - 4*B*q**2)
    return q, ell0, ell1


qpoly, _, _ = chart(s)
assert qpoly.degree() == 4 and qpoly.is_squarefree()


def ordp(x, P):
    return x.valuation(P) if x else Infinity


def support(units, integral):
    primes = {P for u in units for P in K.ideal(u).prime_factors()}
    primes.update(P for u in integral for P, n in K.ideal(u).factor() if n < 0)
    return primes


def witnesses(rows):
    points = {}
    for w in rows:
        P = K.ideal([elt(z) for z in w["prime"]])
        assert P.is_prime() and P not in points
        points[P] = (elt(w["t"]), elt(w["Z"]))
    return points


def dyadic(P, pi, x, y):
    """Test z^2 = x u^2 + y v^2. Remove square factors so the coefficients
    have order 0 or 1. In a primitive triple, u or v is a unit. Set that
    coordinate to 1. Its partial derivative has order at most e+1, so a
    congruence modulo pi^(2e+3) lifts with that coordinate allowed to vary.
    """
    assert P.norm() == 2 and pi.is_integral()
    n = 2*ordp(K(2), P)+3
    I = P**n
    digits = [pi**i for i in range(n)]

    def lift(z):
        z = z/pi**(2*(ordp(z, P)//2))
        u = K(0)
        for i, t in enumerate(digits):
            if ordp(z-u, P) == i:
                u += t
        assert ordp(z-u, P) >= n
        return u

    X, Y = lift(x), lift(y)
    residues = [K(0)]
    for t in digits:
        residues += [z+t for z in residues]
    squares = {I.reduce(t*t) for t in residues}
    sol = any(I.reduce(X+Y*t) in squares or I.reduce(Y+X*t) in squares
              for t in squares)
    return int(not sol)


def bit(P, x, y):
    """Return 1 if the quadratic Hilbert symbol is -1."""
    pi = K.uniformizer(P)
    assert x and y and ordp(pi, P) == 1
    if P.smallest_integer() == 2:
        return dyadic(P, pi, x, y)
    j, l = ordp(x, P), ordp(y, P)
    X, Y = x/pi**j, y/pi**l
    u = (-1)**(j*l % 2)*X**(l % 2)/Y**(j % 2)
    F = P.residue_field("w")
    assert ordp(u, P) == 0
    return int(F(u)**((P.norm()-1)//2) != 1)


# The quartic has squarefree reduction outside the computed support.
S = support([2, c, k, A*A-4*B], [A])
points = witnesses(data["quartic_local"])
assert set(points) == {P for p in (2, 3, 13, 645529) for P in K.primes_above(p)}
assert S <= set(points) and len(points) == 12
for P, (t, z) in points.items():
    assert z and ordp((c*t**4+A*t*t+k)/z**2-1, P) > 2*ordp(K(2), P)
print("Quartic: 12 finite local witnesses, including every bad place.")

# At every other prime, both conics are smooth, the pencil is separable,
# the tangent planes are primitive, and c is a unit.
core = support([2*3*13, D, d, h, H, beta, c], [b0, b1, A, alpha, m, H*b1, H*alpha])
for g, r in ((g0, r0), (g1, r1)):
    assert set(K.ideal([t*r for t in g]).prime_factors()) <= core
points = witnesses(data["finite"])
assert set(points) == core and len(core) == 15
ones = []
for P, (t, z) in points.items():
    q, U, V = chart(t)
    assert z and V and U+a*z
    e, err = ordp(K(2), P), ordp(q/z**2-1, P)
    assert err > 2*e
    # The exact root changes the approximate first tangent by relative
    # order at least ordp(a*z) + err - e - ordp(U+a*z).
    assert ordp(a*z, P) + err - e - ordp(U+a*z, P) > 2*e
    f = r0*r1*(U+a*z)*V/z**2
    value = bit(P, f, c)
    print("C: p=%d e=%d f=%d  v(function)=%d  v(c)=%d  bit=%d" % (
        P.smallest_integer(), P.ramification_index(), P.residue_class_degree(),
        ordp(f, P), ordp(c, P), value))
    if value:
        ones.append(P)
        assert P.norm() == 17 and ordp(c, P) == 0 and ordp(f, P) == -1
        F = P.residue_field("w")
        assert (F(K.gen()), F(beta), F(c)) == (7, 11, 3)
assert len(ones) == 1

intervals = RealIntervalField(2000)
roots = sorted(K.defining_polynomial().roots(AA, multiplicities=False))
assert len(roots) == len(data["real"]) == 4
for root, t in zip(roots, data["real"]):
    phi = K.hom([intervals(root)], intervals, check=False)
    q, U, V = chart(K(QQ(t)))
    assert phi(c) > 0 and phi(q) > 0
    value = phi(r0*r1*V)*(phi(U)+phi(a)*phi(q).sqrt())/phi(q)
    assert not value.contains_zero()
print("Real places: four positive leading coefficients, four points on C.")
print("Sum = 1. Unique contribution at theta = 7 above 17.")
