#!/usr/bin/env python3
"""Independent SageMath audit of the eleven split cubics in the orbit argument.

Run with a Python interpreter that provides SageMath. No online data, no
read from the primary verifier, no use of precomputed curve databases.
"""
from itertools import product

from sage.all import EllipticCurve, GF, QQ, ZZ, polygen, prod
from sage.version import version

if not __debug__:
    raise SystemExit("Enable assertions")


def curve(F):
    assert F.degree() == 3 and F.is_monic() and F.discriminant()
    return EllipticCurve([0,F[2],0,F[1],F[0]])


# Each row gives h, d, the selected fixed-root indices, and the roots of
# the *claimed* integral model. Reconstruct the unscaled model independently.
ROWS = [
    (1, 1, (0,2), (-100,0,243)),
    (1,-3, (0,2), (-729,0,300)),
    (1,-11,(0,1), (-121,0,44)),
    (2, 1, (0,), (-4,0,5)),
    (2,-3, (0,), (-15,0,12)),
    (2,-11,(1,), (0,29645,29744)),
    (2,33, (1,), (-89232,-88935,0)),
    (3, 1, (0,2), (-25,0,3)),
    (3,-3, (0,1), (-3993,0,507)),
    (3,-11,(0,1), (-14641,0,1859)),
    (3,33, (0,1), (-5577,0,43923)),
]


def main():
    print('SageMath', version)
    X = polygen(QQ)
    e = (-2673,972,1100)
    F = prod(X-z for z in e)
    E = curve(F)
    P = E(0,53460)
    S = E(1296,15876)
    assert S.order() == 3
    # Orders at two good primes contradict finiteness of P.
    assert E.discriminant() % 13 and E.discriminant() % 181
    assert E.change_ring(GF(13))(P).order() == 6
    assert E.change_ring(GF(181))(P).order() == 51
    A, B, M = (P+S)[0], (P-S)[0], S[0]
    assert (A,B,M) == (-1056,QQ(3861)/4,1296)
    H = X*(X-A)*(X-B)/(X-M)**2
    # Product of the two x-coordinates given directly by the addition law.
    mid = (F+S[1]**2)/(X-M)**2 - X - M - F[2]
    pair = mid**2-4*F*S[1]**2/(X-M)**4
    assert pair == M**2 * (X-A)*(X-B)/(X-M)**2
    assert X*pair == M**2 * H
    W = tuple(H(z) for z in e)
    assert W == tuple(QQ(a)/4 for a in (-3993,507,33275))
    # Extra zeros are translates of the branch points by S.
    for z,b in zip(e,(792,-468,3564)):
        assert H-H(z) == (X-z)*((X-b)/(X-M))**2
        Q = E(z,0)+S
        assert Q[0] == b and Q.order() == 6
        print('H at',z,'=',H(z),'extra zero',b,'order',Q.order())

    # Normalize by the anchor 5/9, not by an unscaled coordinate.
    anchors = tuple(-QQ(1485)/z for z in e)
    assert anchors == (QQ(5)/9,-QQ(55)/36,-QQ(27)/20)
    C = 1485*anchors[0]
    assert C == 825 and C/33 == 25
    assert (anchors[1]/anchors[0]/(-11)).is_square()
    assert (anchors[2]/anchors[0]/(-3)).is_square()
    assert len(ROWS) == 11
    expect = set(product((1,2,3),(1,-3,-11,33))) - {(1,33)}
    assert {(h,d) for h,d,_,_ in ROWS} == expect
    for h,d,I,rr in ROWS:
        fixed = tuple((W if h == 3 else e)[i] for i in I)
        # Character d enforces squareclass d*(825)^h for the product
        # of h moving X-coordinates. The factors 1296^2 and (X-M)^2
        # in the pair/triple formulas are squares.
        k = d*C**(h%2)*prod(-z for z in fixed)
        U = fixed + ((A,B) if h == 2 else (0,))
        assert len(set(U)) == 3
        # y^2 = k * product(t-u) becomes Y^2 = product(X-k*u).
        G = prod(X-k*z for z in U)
        assert G(k*X) == k**3 * prod(X-z for z in U)
        J = curve(G)
        target = curve(prod(X-r for r in rr))
        assert J.is_isomorphic(target)
        L = J.minimal_model()
        rank = L.rank(use_database=False,only_use_mwrank=True,
                      algorithm='mwrank_lib',proof=True)
        torsion = L.torsion_subgroup().invariants()
        assert rank == 0 and torsion == (2,2)
        assert set(tuple(R) for R in J.torsion_points()) == (
            {(0,1,0)} | {(k*z,0,1) for z in U})
        print('h,d',h,d,'minimal',tuple(L.ainvs()),'rank',rank,
              'torsion',torsion,flush=True)

    # Recheck the auxiliary reduction at 181 independently.
    K = GF(181)
    Ep = E.change_ring(K)
    R,T = Ep(P),Ep(S)
    assert 17*R == -T and all(K(a).is_square() for a in anchors)
    survivors = []
    for n in range(17):
        orbit = [n*R+j*T for j in range(3)]
        if all(not Q or (Q[0]/K(1485)).is_square() for Q in orbit):
            survivors.append(n)
    assert survivors == [0,5,7,10,12]
    print('181, residues',survivors)
    print('All eleven rank and torsion checks passed.')


if __name__ == '__main__':
    main()
