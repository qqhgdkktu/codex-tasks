"""Recompute the S3457 exceptional equations by directly doubling the point.

This check uses Sage rational polynomial roots instead of the modular sieve.
It also checks repetition, zero radicands and the actual exceptional point.
"""
from sage.all import QQ, PolynomialRing, EllipticCurve
from itertools import combinations
from pathlib import Path
import csv

if not __debug__:
    raise RuntimeError("Enable assertions")


def main():
    source = Path(__file__).resolve().parents[1]/'unbounded/S3457.csv'
    with source.open() as f:
        row, = csv.reader(f)
    T = tuple(map(QQ,row[1].split()))
    R = PolynomialRing(QQ,'x')
    x = R.gen()
    labels = [R(0)]+[R(u*v) for u,v in combinations(T,2)]+[x*t for t in T]
    assert len(set(labels))==22 and all((1+u[0]).is_square() and u[0]!=-1 for u in labels)
    roots = set()
    identities = []
    count = 0
    def inspect(f):
        nonlocal count
        assert f
        if f.degree()>0:
            roots.update(f.roots(multiplicities=False))
            count += 1
    for v in labels:
        inspect(1+v)
    for u,v in combinations(labels,2):
        inspect(u-v)
    for I in combinations(range(22),3):
        a,b,c = (1+labels[i] for i in I)
        d = 4*a*b*c
        # The tangent slope squared is (ab+bc+ca)^2 / (4abc).
        # x(2P) = 1+F/d.  Hit x(P) or hit one of the three roots.
        F = (a*b+b*c+c*a)**2 - d*(a+b+c)
        for k,f in enumerate((F,F+d*a,F+d*b,F+d*c)):
            if not f:
                identities.append((I,k))
            else:
                inspect(f)
    assert identities==[((6,8,11),0)]
    U,V,W = (labels[i][0] for i in (6,8,11))
    assert (U,V,W)==(QQ(33)/16,-QQ(275)/324,-QQ(3)/4)
    E = EllipticCurve([0,U+V+W,0,U*V+V*W+W*U,U*V*W])
    P = E(1,QQ(49)/144)
    assert P.order()==3
    live = [r for r in roots if r and r not in T and all((1+t*r).is_square() for t in T)]
    assert not live and count==4037 and len(roots)==3609
    print('S3457: one constant order-three identity',identities)
    print('Nonconstant event polynomials:',count)
    print('Distinct rational roots (including zero):',len(roots))
    print('Admissible extensions among the exceptional roots:',len(live))


if __name__=='__main__':
    main()
