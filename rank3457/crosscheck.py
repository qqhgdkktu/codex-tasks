"""Sage cross-check using divisor arithmetic. Run from the repository root."""
if not __debug__: raise SystemExit("Enable assertions")
from sage.all import *


import json,csv
T=list(map(QQ,next(csv.reader(open("unbounded/S3457.csv")))[1].split()))
f=json.load(open("unbounded/genus2/certificates/fast_cert.json"))
B=matrix(ZZ,[list(map(ZZ,x["coords"][:4])) for x in f["selmer"]["basis"]])
E=EllipticCurve([0,601,0,-4469256,53460**2])
P=E(0,53460)
M=38*prod(q for q,r in json.load(open("unbounded/elliptic/cert.json")))
def cols(p):
    return matrix(GF(2),[[(1-legendre_symbol(x,p))//2 for x in row] for row in B.rows()])
R=PolynomialRing(QQ,'x')
x=R.gen()
F=prod(x-a for a in T)
for triples in [[(4799,268),(111821,9328),(172969,43326)]]:
    H=matrix(GF(2),0,7)
    for p,r in triples:
        assert M%r==0
        K=GF(p)
        L=E.change_ring(K)
        W=L(0,53460)
        assert r*W==L(0)
        g=F.change_ring(K)
        assert g.is_squarefree() and g.degree()==6
        n=ZZ({4799:22937600,111821:12500303872,172969:29934682112}[p])
        a=[K(t) for t in T]
        chi=[-1]*p
        chi[0]=0
        for i in range(1,p):chi[(i*i)%p]=1
        ai=list(map(int,a))
        n1=2+int(p)+sum(chi[prod(i-z for z in ai)%p] for i in range(p))
        assert abs(2*(n+p)-n1*n1-p*p-1)<=4*p
        W1=list(map(K,f['curve']['quintic_roots']))
        ff=prod(g.parent().gen()-u for u in W1)
        Cc=HyperellipticCurve(ff)
        J=Cc.jacobian()(K)
        z=K(QQ(f['curve']['P0_W']))
        DP=J([ff.parent().gen()-z,ff.parent()(ff(z).sqrt())])
        assert n*DP==J(0)
        order=n
        for pp,e in factor(n):
            while order%pp==0 and (order//pp)*DP==J(0):
                order//=pp
        pol=(n1,order)
        assert order*8>4*p and n%(8*order)==0,pol
        C=cols(p)
        assert C[:4].rank()==3 and C[:5].rank()==4
        H=H.stack(C[:4].right_kernel().basis_matrix()*C.transpose())
        print(p,'r=',W.order(),'(#C, ord D0)',pol,'N=',n,'lambda=',n.valuation(2)-3,'H',H.rows(),flush=True)
    assert H.rank()==3
L=[29,31,37,59,73,83,139,151]
C=[cols(p) for p in L]
for v in list(VectorSpace(GF(2),7))[1:]:
    assert matrix([v*cc for cc in C]).rank()==4
print('All 127 maps have rank four',flush=True)
fields=[]
for mask,(a,b,c),ds in json.load(open("rank3457/divisors/examples.json")):
    f=a*x**2+b*x+c
    assert f.is_irreducible()
    K=NumberField(f,'th')
    W=F(K.gen())
    assert not W.is_square()
    for d in ds:
        assert (W/d).is_square()
        assert all(not ZZ(d*z).is_square() for z in fields)
        assert not ZZ(d).is_square()
        fields.append(d)
    for i,ai in enumerate(T[:4]):
        assert (f(ai)/f(T[-1])/prod(B[j,i] for j in range(7) if mask>>j&1)).is_square()
print('26 fields pass',flush=True)
