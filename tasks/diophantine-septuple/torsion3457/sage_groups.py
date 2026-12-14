"""Sage cross-checks of the fixed groups, twists, local periods and 21 pencils."""
from sage.all import QQ, EllipticCurve, PolynomialRing, prod, prime_range, pari
from collections import Counter
from itertools import combinations
from pathlib import Path
import csv

if not __debug__:
    raise RuntimeError("Enable assertions")
here=Path(__file__).resolve().parent
T=tuple(map(QQ,next(csv.reader((here/"S3457.csv").open()))[1].split()))
old=(QQ(0),)+tuple(a*b for a,b in combinations(T,2))
base=(QQ(0),)+T
R=PolynomialRing(QQ,"s")
s=R.gen()

def curve(a,b,c):
    return EllipticCurve([0,a+b+c,0,a*b+b*c+a*c,a*b*c])

counts=Counter()
for I in combinations(range(16),3):
    E=curve(*[old[i] for i in I])
    n=E.torsion_order()
    assert n==(12 if I==(6,8,11) else 4)
    counts[n]+=1
print("Fixed torsion orders and numbers of curves",dict(counts))
abscissae=[]
for I in combinations(range(7),3):
    a,b,c=(base[i] for i in I)
    E=curve(a,b,c)
    for x in E.division_polynomial(3).roots(QQ,multiplicities=False):
        abscissae.append((I,str(x),int(((x+a)*(x+b)*(x+c)).squarefree_part())))
assert abscissae==[((2,3,5),"185/108",15)]
print("Scaled triples, rational 3-division abscissae",abscissae)
E=curve(0,-729,-825)
assert E.torsion_order()==4 and tuple(E.pari_curve().ellrank(0)[:2])==(0,0)
print("Twist exclusion curve, PARI rank bounds 0 0, torsion 4")
genera=Counter()
for u,v in combinations(base,2):
    H=(s-1)*(s+1)**3
    D=v*(1+2*s)-u*s**3*(2+s)
    assert 4*D*(QQ(3)/4)+3*u*H==3*(v-u)*(1+2*s)
    assert 4*D*(QQ(3)/4)+3*v*H==3*(v-u)*s**3*(s+2)
    fs=[3*(v-u)*(4*D+3*t*H) for t in base]
    assert all(f(1)==(6*(v-u))**2 for f in fs)
    assert prod(fs).is_squarefree()
    for f in fs[1:]:
        assert f.degree()==4
        g=(fs[0]*f).degree()
        genera[(g-1)//2]+=1
assert genera=={2:36,3:90}
print("Genus of the two-factor hyperelliptic quotients",dict(genera))

# All 20 triples have infinite-order base points at z=0.
seen=0
for I in combinations(range(6),3):
    a,b,c=(T[i] for i in I)
    k=a*b*c
    E=curve(a*b,a*c,b*c)
    P=E(0,k)
    assert all(n*P for n in (3,4,6,8)) and not P.is_finite_order()
    if I==(1,2,4):
        z9=(9*P)[0]/k
        assert z9==QQ("-214206184829720117353180612054384847941382110815403875175/614745014931156155880499100646057044573587289545076220676")
        assert all(1+t*z9>0 for t in T)
        for j,q in enumerate((43,19,13)):
            outer=[1+T[i]*z9 for i in (0,3,5)]
            assert [pow(int(t.numerator()*t.denominator()),(q-1)//2,q) for t in outer]==[q-1 if i==j else 1 for i in range(3)]
    for m in range(3,62,2):
        z=(m*P)[0]/k
        if not z or z in T or any(1+z*t<=0 for t in T):
            continue
        assert all((1+z*T[i]).is_square() for i in I)
        rest=[1+z*T[i] for i in range(6) if i not in I]
        if all(not prod(J).is_square() for n in (1,2,3) for J in combinations(rest,n)):
            seen+=1
            print("Example",tuple(i+1 for i in I),"m",m,"height digits",len(str(max(abs(z.numerator()),z.denominator()))))
            break
print("Examples with exactly three rational tests and independent residual classes",seen)
assert seen==20

E=pari.ellinit([0,601,0,-4469256,2857971600])
periods=[tuple(map(int,t.split())) for t in (here/"periods.txt").read_text().splitlines()]
assert [p for p,r in periods]==list(prime_range(13,130469))
for p,r in periods:
    assert int(pari.ellinit(E,p).ellorder([0,53460]))==r
print("PARI orders verified",len(periods))
