"""Recompute the finite denominator screen using finite-field elliptic curves."""
from collections import Counter
import json
from pathlib import Path
from sage.all import ZZ,QQ,EllipticCurve,GF,kronecker,prime_range,prod,gcd
from sage.version import version
if not __debug__:
    raise SystemExit('Enable assertions')
root=Path(__file__).resolve().parents[2]
E=EllipticCurve([0,601,0,-4469256,53460**2])
P=E(0,53460)
assert E.rank(proof=True,use_database=False)==1
G,=E.gens(proof=True,use_database=False)
assert (G-P).is_finite_order() or (G+P).is_finite_order()
print('SageMath',version,'rational generators modulo torsion',G,E.torsion_subgroup())
T=list(map(QQ,(root/'unbounded/S3457.csv').read_text().split(',')[1].split()))
def modulus(v,f):
    return v*prod(q for q,r in json.loads((root/'unbounded/elliptic'/f).read_text()))
M=modulus(4,'uniform.json')
M5=modulus(38,'cert.json')
K=GF(97**3,name='t',modulus=[-2,0,0,1])
t=K.gen()
C=E.change_ring(K)
R=C(21+2*t+13*t*t,30+86*t+24*t*t)
assert 3*R==C(0,53460)
assert C(R[0]**97,R[1]**97)-R==C(8,20)
assert E.change_ring(GF(13)).cardinality()==12
print("Sage verified both reductions for the Galois action on thirds")
C=Counter(); A=[]; F=[]
passed12=[]
primes=set()
for a in T:
    primes.update(a.support())
assert len([p for p in primes if p>=7])==28
passed=[]
for p in sorted(primes):
    if p<7:
        continue
    if all(kronecker(5*a.numerator()*a.denominator(),p)==1 for a in T if a.valuation(p)==0):
        passed.append((p,sum(a.valuation(p) for a in T)))
assert passed==[(367,-2),(2011,1),(8677,-2),(12343,-2),(1056169,-2),(2411342179,-2)]
for p in prime_range(13,47948):
    if kronecker(-3,p)!=1 or kronecker(-11,p)!=1:
        continue
    K=GF(p)
    eq=E.change_ring(K)
    R=eq(0,53460)
    if p<=3853 and gcd(M,R.order())==1:
        A.append((p,R.order()))
    if p in primes:
        assert gcd(M5,R.order())>1
        continue
    if not all(K(a*9/5).is_square() for a in T):
        continue
    C[0]+=1
    if not K(3).nth_root(3,all=True):
        continue
    C[1]+=1
    if not R.division_points(4):
        continue
    C[2]+=1
    if R.division_points(3):
        passed12.append(p)
    if gcd(6,R.order())>1:
        continue
    C[3]+=1
    if gcd(M5,R.order())==1:
        C[4]+=1
        F.append((p,R.order()))
assert A==[(3853,313)] and F==[(47947,4003)]
assert list(C[k] for k in range(5))==[141,40,26,14,1]
print("Support",passed)
print("Sage order cuts",A,F,C)

assert len(passed12)==19
print("Also 3-divisible, after the 4-division and cube tests:", len(passed12), passed12)
