"""Independent finite-group proof of the six lower bounds for S3457.
SageMath's Jacobian group law and two reductions modulo ell. No jets.
"""
import csv
from fractions import Fraction as Q
from math import isqrt, prod
from pathlib import Path
from sage.all import GF, HyperellipticCurve, PolynomialRing, ZZ

# ell, prime excluding torsion, primes for two reductions, normalized images
# -1 encodes (0,1), and k >= 0 encodes (1,k) in the projective line.
TESTS = [
    (7,83,61,103,1,6),
    (11,79,83,89,10,9),
    (3,83,71,149,1,0),
    (13,29,41,113,12,-1),
    (7,97,61,83,6,2),
    (3,31,71,149,2,1),
]

def reduce_pair(A, t, p, ell):
    assert ZZ(p).is_prime() and p > 2 and p != ell
    def red(v):
        return v.numerator * pow(v.denominator,-1,p) % p
    B = [red(a) for a in A]
    assert len(set(B + [0])) == 6
    g = prod(1 + t*a for a in A)
    v = Q(isqrt(g.numerator), isqrt(g.denominator))
    assert v*v == g > 0
    F = GF(p)
    u = PolynomialRing(F,'u').gen()
    C = HyperellipticCurve(prod(1 + b*u for b in B))
    J = C.jacobian()(F)
    W, R = J(C(0,1)), J(C(red(t),red(v)))
    s, s2 = C.count_points(2)
    n = (s*s+s2)//2-p
    assert n*W == n*R == J(0)
    if n % ell:
        return n, None
    h = n//ell
    assert h % ell
    U, V = h*W, h*R
    assert U != J(0) or V != J(0)
    if U == J(0):
        return n, -1
    k, = [j for j in range(ell) if j*U == V]
    return n, k

def main():
    data = Path(__file__).resolve().parents[1] / 'S3457.csv'
    T = tuple(map(Q,next(csv.reader(data.open()))[1].split()))
    assert len(T) == len(set(T)) == len(TESTS)
    for i, t in enumerate(T):
        ell, r, p, q, j, k = TESTS[i]
        assert ZZ(ell).is_prime() and j != k
        A = [a for a in T if a != t]
        vals = [reduce_pair(A,t,v,ell) for v in (r,p,q)]
        assert [x[1] for x in vals] == [None,j,k]
        print('omitted', i+1, 'ell',ell, 'at',r,p,q, 'orders and slopes',vals)
    print('All six five-factor Jacobians of S3457 have rank at least two.')

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
