"""Independent local arithmetic. Use ordinary p-adic interpolation with split support."""
from sage.all import GF, QQ, ZZ, Qp, PolynomialRing, HyperellipticCurve, EllipticCurve, prod, matrix
from itertools import combinations
from pathlib import Path
import csv
if not __debug__: raise RuntimeError("Enable assertions")

here=Path(__file__).parent
T=tuple(map(QQ,next(csv.reader((here/"S3457.csv").open()))[1].split()))
p=83
k=GF(p)
K=Qp(p,prec=140)
R=PolynomialRing(K,"s")
s=R.gen()

def read_line(F,q,n):
    ts=[t/(1+t*q) for t in F]
    f=prod(1+K(t)*s for t in ts)
    V=PolynomialRing(k,"v")
    v=V.gen()
    g=prod(1+k(t)*v for t in ts)
    C=HyperellipticCurve(g)
    J=C.jacobian()(k)
    D=J(C(0,1))
    assert n*D==J(0) and all((n//l)*D != J(0) for l in ZZ(n).prime_divisors())
    pts=[a for a in range(1,p) if g(a) and g(a).is_square()]
    a,b=pts[:2]
    h,j=f(a).sqrt(),f(b).sqrt()
    U=(s-a)*(s-b)
    W=h+(s-a)*(j-h)/(b-a)
    for _ in range(n):
        L=W+U*((1-W[0])/U[0])
        H,rem=(f-L*L).quo_rem(s*U)
        assert not rem
        U=H*H[2]**(-1)
        W=(-L)%U
    assert (f-W*W)%U==0
    assert (W(a)-h).valuation()>=1 and (W(b)-j).valuation()>=1
    assert all(U(t).valuation()>=1 and U(t).precision_absolute()>=2 for t in (a,b))
    A=-k(U(a)/p)/k((a-b)*h)
    B=-k(U(b)/p)/k((b-a)*j)
    return int(A+B),int((k(q)+a)*A+(k(q)+b)*B)


expected=[(834,(79,12)),(278,(62,62)),(264,(27,54)),(264,(0,11)),
          (524,(27,66)),(524,(8,41)),(152,(38,25)),(76,(53,70)),
          (252,(69,45)),(84,(33,75)),(746,(21,33)),(746,(17,57)),(788,(74,73))]
models=[(T[:i]+T[i+1:],q) for i in range(6) for q in (QQ(0),T[i])]
models.append((tuple(u-T[-1] for u in T[:-1]),QQ(0)))
for (F,q),(n,answer) in zip(models,expected):
    got=read_line(F,q,n)
    assert got==answer,(got,answer)
print("Sage: 13 finite orders and split p-adic translations agree at 83.")

def rank(I):
    t=T[I[0]] if len(I)==4 else QQ(0)
    ts=[T[i]-t for i in I[-3:]]
    d=prod(ts)
    a,b,c=[d/t0 for t0 in ts]
    E=EllipticCurve([0,a+b+c,0,a*b+b*c+a*c,a*b*c])
    ps=[]
    for z in (QQ(0),)+tuple(t0 for i,t0 in enumerate(T) if i not in I):
        x=z/(1+t*z)
        ps.append(E(d*x,d*prod((1+u*x).sqrt() for u in ts)))
    rows=[]
    from sage.all import prime_range
    for l in prime_range(13,500):
        if any(c0.denominator()%l==0 for c0 in (a,b,c)) or any(P[0].denominator()%l==0 for P in ps):
            continue
        if E.discriminant().valuation(l)!=0:continue
        L=E.change_ring(GF(l))
        N=L.cardinality()
        if N%5 or N%25==0: continue
        R=[(N//5)*L([P[0],P[1]]) for P in ps]
        if all(P==L(0) for P in R):continue
        e=next(P for P in R if P!=L(0))
        v=[n*e for n in range(5)]
        rows.append([v.index(P) for P in R])
    return int(matrix(GF(5),rows).rank())

from collections import Counter
bounds={I:rank(I) for u in (3,4) for I in combinations(range(6),u)}
for u in (3,4,5,6):
    groups=Counter(sum(r for J,r in bounds.items() if set(J).issubset(I))
                   for I in combinations(range(6),u))
    print("Sage elliptic contributions for size",u,dict(groups))
    assert groups=={3:{1:1,3:9,4:10},4:{12:3,17:9,19:3},5:{44:3,52:3},6:{110:1}}[u]
