from sage.all import *
from sage.version import version
print(version)
e1=-2673;e2=972;e3=1100
X=polygen(QQ)
F=(X-e1)*(X-e2)*(X-e3)
E=EllipticCurve([0,F[2],0,F[1],F[0]])
P=E(0,53460); S=E(1296,15876)
print(E,P,S,3*S)
surv={(a,b) for a in range(1,5040,4) for b in range(3)}
for p in (19,23,29,31,43,53,61,67,79,83,89,107,113,431,13,59):
    Ep=E.change_ring(GF(p))
    U=Ep(P)
    T=Ep(S)
    m=U.order()
    assert 5040%m==0
    eligible={(a,b) for a in range(m) for b in range(3) if (a*U+b*T).is_zero() or (a*U+b*T)[0].is_square()}
    surv={(a,b) for a,b in surv if (a%m,b) in eligible}
    print('sieve',p,m,[len([a for a,b in surv if b==j]) for j in range(3)],'witness primes',kronecker(22,p),2520%m)
print('survivors',surv)
K=QuadraticField(22,'w')
w=K.gen()
t=polygen(K)
c=QQ(e3)/e1
i=e3
h=(t*t-c)**2-4*QQ(i)/e2*t*(t-1)*(t-c)
g=t*t-(40*w+550)*t/243-(4000*w+30700)/59049
gc=t*t-(-40*w+550)*t/243-(-4000*w+30700)/59049
print('factor',h==g*gc)
print('resultant',factor(QQ(g.resultant(gc))))
print('discriminant',g.discriminant(),g.discriminant().is_square())
print('normg0',factor(g(0).norm()))
D=matrix(GF(2),[[(1-kronecker(x,p))//2 for x in (-1,2,3,5,7,11)] for p in (13,29,59,61,79)])
print(D,D.rank(),D.right_kernel())
A=10*w-55
B=100*w-475
print('scale',(i*g[1]/A).sqrt(),i*i*g[0]/B==(i*g[1]/A)**2)
print(K.class_number(proof=True),K.discriminant(),K.unit_group(proof=True).gens_values(),K.minkowski_bound())
for a,b in [(A,B),(-2*A,A*A-4*B)]:
    C=EllipticCurve([0,a,0,b,0])
    print(a,b,'disc',a*a-4*b,'norm b',b.norm(),factor(b.norm()),'fact',K.ideal(b).factor())
    for pp in K.ideal(b).prime_factors():
        print('prime',pp,pp.gens_reduced(),pp.norm(),b.valuation(pp))
    for p in (13,29,59,61,79):
        print('torsion',p,[C.reduction(pp).order() for pp in K.primes_above(p)])
    print('exact',C.torsion_subgroup())
assert surv=={(1,0)}
assert g*gc==h and QQ(g.resultant(gc))==QQ(2**11*5**4*7**3*11)/3**20
assert D.rank()==5 and D*vector(GF(2),[0,1,0,0,0,1])==0
scale=(220+70*w)/27
assert i*g[1]==A*scale**2 and i*i*g[0]==B*scale**4
