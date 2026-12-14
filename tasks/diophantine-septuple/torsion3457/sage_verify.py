"""Independent check by division polynomials and x-coordinate duplication.
Run with SageMath's Python. This script does not use check.py.
"""
from sage.all import QQ, PolynomialRing, EllipticCurve, prod
import csv
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O")

with Path(__file__).with_name("S3457.csv").open(newline="") as stream:
    row, = csv.reader(stream)
    T = [QQ(s) for s in row[1].split()]
R = PolynomialRing(QQ, "x")
x = R.gen()
labels = [R(0)]+[R(p*q) for p,q in combinations(T,2)]+[t*x for t in T]
good = {QQ(u) for u in ("-5184/3125","-459/500","-32/45","28/45","13/20")}
roots, singular = defaultdict(set), set()
fixed, n = [], 0


def rational(f):
    assert f
    return {r for r in f.roots(QQ, multiplicities=False) if r}


def conditions(a, b, c):
    # y^2=h^3+A*h^2+B*h+D. P has h=0. h(2P)=U/V.
    A, B, D = a+b+c, a*b+a*c+b*c, a*b*c
    U, V = B**2-4*A*D, 4*D
    W = U**3+A*U**2*V+B*U*V**2+D*V**3
    yield 4, W
    # psi_3 at 2P, in homogeneous coordinates
    yield 36, 3*U**4+4*A*U**3*V+6*B*U**2*V**2+12*D*U*V**3+(4*A*D-B**2)*V**4
    # h(4P)=L/M. It must be a root of the cubic for order 8.
    L = U**4-2*B*U**2*V**2-8*D*U*V**3+(B**2-4*A*D)*V**4
    M = 4*V*W
    for v in (a, b, c):
        yield 8, L+v*M


def twist_order(a, b, c):
    d = a*b*c
    E = EllipticCurve([0,d*(a+b+c),0,d**2*(a*b+a*c+b*c),d**4])
    P = E(0,d**2)
    for k in (3,4,6,8):
        if not k*P:
            return k
    return 0


for u in labels:
    singular.update(rational(1+u))
for u, v in combinations(labels,2):
    singular.update(rational(u-v))
assert set(T).issubset(singular)
for I in combinations(range(22),3):
    f = [1+labels[i] for i in I]
    for k, equation in conditions(*f):
        if not equation:
            assert I[-1] < 16
            fixed.append((I, twist_order(*(v[0] for v in f))))
            continue
        if I[-1] < 16:
            continue
        n += 1
        for r in rational(equation)-singular:
            roots[r].add((I, k))

assert fixed == [((6,8,11),3)] and n == 4900
all_roots = set(roots) | singular
print("Direct polynomials", n, "fixed", fixed)
print("Degeneracies", len(singular), "regular roots", len(roots), "total", len(all_roots))
print("SHA256 of sorted nonzero roots", sha256("".join(str(q)+"\n" for q in sorted(all_roots)).encode()).hexdigest())
assert len(all_roots) == 3611
passed = {q for q in all_roots-set(T) if sum((1+t*q).is_square() for t in T) >= 2}
assert passed == good and not (passed & singular)
order_counts = Counter()
orders_at = defaultdict(set)
for q in sorted(roots):
    for I,k in sorted(roots[q]):
        order = twist_order(*[1+labels[i](q) for i in I])
        assert order and (order == k or (k == 36 and order in (3,6)))
        order_counts[order] += 1
        orders_at[q].add(order)
        if q in passed:
            assert order == 3
            print(q, I, "order", order)
        if order in (6,8):
            print("higher torsion", q, I, order)
assert {q for q in roots if orders_at[q].isdisjoint({3,4})} == {QQ(36)/127, QQ(36)/43, QQ(12)/5}
assert order_counts == {3:1421,4:2162,6:3}
print("Incidences by exact order", dict(order_counts))

# Verify the two three-hit values via the original Dujella orbit.
E = EllipticCurve([0,601,0,-4469256,2857971600])
P, S = E(0,53460), E(1296,15876)
assert S.order() == 3 and not P.is_finite_order()
assert [(P+j*S)[0]/1485 for j in (0,1,2)] == [0,QQ(-32)/45,QQ(13)/20]
assert [(5*P+j*S)[0]/1485 for j in (0,1,2)] == [T[i] for i in (0,3,5)]
print("Both three-hit values are z(P +/- S). The complementary entries are z(5P+jS).")
