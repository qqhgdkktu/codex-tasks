"""Fixed curves and polynomial identities used to exclude the one-shift torsion cases."""
from sage.all import QQ,EllipticCurve,pari,GF,PolynomialRing
from data import require

for a4,a2,a6 in [(4,5,0),(0,0,-108)]:
    E=EllipticCurve(QQ,[0,a2,0,a4,a6])
    r=pari.ellinit(list(E.a_invariants())).ellrank(0)
    require(int(r[0])==int(r[1])==0,'rank')
    ns=[int(E.change_ring(GF(p)).cardinality()) for p in (5,7)]
    require(ns==([8,8] if a4 else [6,3]),'orders')
    require(E.rank(proof=True,use_database=False,only_use_mwrank=False,algorithm='pari')==0,'Sage rank')
    pts=E.torsion_points()
    require(len(pts)==(8 if a4 else 1),'torsion')
    print(E,r,ns,pts)
K=PolynomialRing(QQ,'s').fraction_field()
s=K.gen()
x=1/(s**2-1)
L=(2*s-1)/((s-1)**3*(s+1))
require(3*x**4+4*(1+L)*x**3+6*L*x**2-L**2==0,'3-division')
t=2/(s**2-1)
require((2*t+1)/(t**3*(t+2))==(s**2-1)**3*(s**2+3)/(16*s**2),'cube')
require(12**3*(s**2+3)/(16*s**2)-108==(18/s)**2,'fixed cubic')
print('rational function identities verified')
