"""Exclude rational 4-torsion everywhere and 3-torsion outside 21 moving triples.
Requires the proved divisibility at the small auxiliary primes only.
"""
from check import T, old, anchor, square, primes, divide, primitive, evalmod
from math import gcd, prod
from itertools import combinations
from functools import lru_cache
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions")

def good(p,entries):
    return p>=13 and all(t.denominator%p for t in entries+T)


def red(x,p):
    return x.numerator*pow(x.denominator,-1,p)%p


@lru_cache(maxsize=None)
def squares(p):
    return {i*i%p for i in range(p)}


def no_three(I,p,twists):
    z=[red(a,p) for a in I]
    if len(set(z))<3:
        return False
    a,b,c=z
    A=(a+b+c)%p
    B=(a*b+a*c+b*c)%p
    D=a*b*c%p
    sq=squares(p)
    for t in range(p):
        if (3*t**4+4*A*t**3+6*B*t**2+12*D*t+4*A*D-B**2)%p==0:
            if twists or ((t+a)*(t+b)*(t+c))%p in sq:
                return False
    return True


def four_tests(I,twists):
    a,b,c=I
    for u,v in ((b-a,c-a),(a-b,c-b),(a-c,b-c)):
        if twists:
            assert not square(u/v)
        else:
            assert any(good(p,I) and red(q,p) not in squares(p)
                       for q in (u,v) for p in primes)


def regular(I,twists=False):
    four_tests(I,twists)
    return next(p for p in primes if good(p,I) and no_three(I,p,twists))


def nodal(w):
    # A translated pair of roots coalesces, leaving Y²=Z²(Z+w).
    for q in (w,-w):
        assert any(good(p,(w,)) and red(q,p) not in squares(p) for p in primes)
    if w==Q(-3,4):
        return None
    return next(p for p in primes if good(p,(w,)) and p%3==1 and red(w,p) not in squares(p))


def special():
    # The sole scaled triple with a rational 3-division abscissa.
    a,b,c = T[1],T[2],T[4]
    four_tests((a,b,c),True)
    A,B,C = a+b+c,a*b+a*c+b*c,a*b*c
    f = primitive([4*A*C-B*B,12*C,6*B,4*A,3])
    root = Q(185,108)
    g = divide(f,root)
    assert g == (492925,-336420,-322704,233280)
    assert g[-1]%13 and all(evalmod(g,i,13) for i in range(13))
    assert prod(root+t for t in (a,b,c))==15*Q(49,486)**2
    # X=36/z^2 on Y^2=X(X-729)(X-825) if x=15 z^2.
    assert -36*15*a==825 and -36*15*b==729
    pairs=[(u,v,u*v//gcd(u,v)**2) for u in (1,3,5,11,15,33,55,165)
           for v in (1,-1,2,-2,3,-3,6,-6)]
    counts=[len(pairs)]
    for m in (16,9,25,121):
        def possible(row):
            U,V,W=[{k*s%m for s in squares(m)} for k in row]
            return any(gcd(i,j,m)==1 and (i-729*j)%m in V and (i-825*j)%m in W
                       for i in U for j in squares(m))
        pairs=[row for row in pairs if possible(row)]
        counts.append(len(pairs))
    assert counts==[64,24,10,5,4]
    assert set(pairs)=={(1,1,1),(1,-6,-6),(33,-1,-33),(33,6,22)}
    for p,n in [(7,8),(13,12)]:
        assert len({0,729%p,825%p})==3
        assert 1+sum((y*y-i*(i-729)*(i-825))%p==0 for y in range(p) for i in range(p))==n
    print("Descent for x=15 z^2",counts,"reduction orders 8 and 12")


def run():
    old_tests={}
    for I in combinations(range(16),3):
        triple=tuple(old[i] for i in I)
        if I==anchor:
            four_tests(triple,False)
        else:
            old_tests[I]=regular(triple)
    fixed=[old_tests[0,i,j] for i,j in combinations(range(1,16),2)]
    nodal_tests=[nodal(w) for w in old[1:]]
    special()
    scaled=[regular(I,True) for I in combinations((Q(0),)+T,3) if I!=(T[1],T[2],T[4])]
    counts=(len(old_tests),len(fixed)*6,nodal_tests.count(None)*21,
            sum(p is not None for p in nodal_tests)*21,1+len(scaled))
    assert counts==(559,630,21,294,35)
    assert sum(counts)==1539
    print("old, one moving with two nonzero fixed, exceptions, nodal, scaled", counts)
    print("largest 3-division witness primes", max(old_tests.values()),
          max(fixed), max(p for p in nodal_tests if p), max(scaled))
    print("Rational 4-torsion excluded for 1540 curves.")
    print("Rational 3-torsion excluded for 1518 curves. 21 remain, plus the fixed example.")


if __name__=="__main__":
    run()
