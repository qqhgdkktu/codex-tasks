"""S4133: rank one after omitting the negative member of the zero pair.
The six coefficients for the sextic conversion are form parameters only.
"""
import csv
from fractions import Fraction as Q
from itertools import combinations
from math import prod
from pathlib import Path
import jet, macaulay, omissions, replay
from sage.all import GF, HyperellipticCurve, PolynomialRing, ZZ, QQ

HERE = Path(__file__).resolve().parent
T = tuple(map(Q,next(csv.reader((HERE.parent/'S4133.csv').open()))[1].split()))
A = T[1:]

def rank():
    path = HERE/'certificates'/'exception-0.json'
    data = replay.setup(path, five=True)
    obj, c = data[:2]
    # x = e/(1+e), multiply the transformed rhs by (1+e)^6.
    assert tuple(map(Q,c['sextuple'])) == tuple(a+1 for a in A)+(Q(1),)
    coeff = list(map(QQ,c['sextuple']))
    z = PolynomialRing(QQ,'z').gen()
    assert prod(1+v*z for v in coeff) == (1+z)**6*prod(1+QQ(a)*z/(1+z) for a in A)
    L,M = map(QQ,(c['quintic_scale'],c['quintic_offset']))
    assert [L+M+L/QQ(a) for a in A] == list(map(QQ,c['quintic_roots']))
    assert len(obj['selmer']['basis']) == 7
    replay.independently_bound(*data)
    curves = replay.curves(*data,five=True)
    print('Macaulay',*macaulay.check(path,five=True))
    sign,gap = replay.independent_local(data,curves,five=True)
    assert sign == -1 and gap >= 32
    print('S4133 five-factor model: rank one, pairing of eps_1 and eps_2',sign)

def disk():
    p = 139
    coeff = [jet.red(t,p) for t in T]
    squares = {i*i % p for i in range(p)}
    assert coeff == [4,65,96,44,12,104]
    assert {a in squares for a in coeff} == {True,False}
    admitted = [x for x in range(p) if all((1+a*x)%p in squares for a in coeff)]
    assert admitted == [0,12]
    assert [jet.red(a,p*p) for a in A] == [1177,6212,16863,7796,19008]
    assert omissions.vector(A,Q(0),p) == (30,69,61)
    f = jet.poly(A+(Q(0),),p*p)
    assert f == [1,12414,16946,6552,16352,17826]
    a = [138,103,0,94,106,60,15,119,102,8,63,75,5,25,30,53]
    b = [1,84,47,93,67,125,8,81,10,18,53,45,25]
    assert jet.norm_check(f,p,30,a,b) == (29,101) and 29*61%139 == 101
    print('S4133 residues',admitted,'at 139. Order 30. Norm 29. Obstruction 101. Direction (69,61).')

def finite(p,card,orders):
    B = [jet.red(a,p) for a in A]
    assert len(set(B+[0])) == 6 and ZZ(p).is_prime()
    F = GF(p)
    u = PolynomialRing(F,'u').gen()
    C = HyperellipticCurve(prod(1+b*u for b in B))
    J = C.jacobian()(F)
    s,s2 = C.count_points(2)
    assert (s*s+s2)//2-p == card
    for v,n in orders.items():
        w = F(prod(1+b*v for b in B)).sqrt()
        assert w != 0
        D = J(C(v,w))
        assert n*D == J(0) and all((n//r)*D != J(0) for r in ZZ(n).prime_divisors())
        # Repeat by successive additions, with the local abscissa at v.
        f = [1]
        for b in B:
            f = jet.mul(f,[1,b*pow(1+b*v,-1,p)%p],p)
        assert jet.order(f,p) == n
    print('S4133 p',p,'curve counts',s,s2,'Jacobian order',card,'point orders',orders)

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    assert len(T) == len(set(T)) == 6 and 0 not in T and T[0]*T[-1] == -1
    assert all(jet.square(1+a*b) for a,b in combinations(T,2))
    rank()
    disk()
    finite(127,14720,{0:920})
    finite(139,16800,{0:30,12:150})
    assert 14720%5 == 0 and 14720%25 and 920%5 == 0
    assert 150%25 == 0 and 30%25
    print('Verified the rank and local data excluding S4133 independently of height.')
