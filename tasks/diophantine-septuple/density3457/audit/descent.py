from sage.all import *
from itertools import product
K=QuadraticField(22,'w'); w=K.gen(); O=K.ring_of_integers()
eps=197+42*w; pi=-5-w; pq=w-5
A=10*w-55;B=100*w-475
assert B==-25*pi**2/eps and A**2-4*B==125*pi**3*pq/eps
assert (14+3*w).norm()==-2 and pi*pq==3
print('Minkowski bound',K.minkowski_bound(),K.class_number(proof=True))
print('unit indices',[(n,ZZ(22*n*n+1).is_square()) for n in range(1,43) if ZZ(22*n*n+1).is_square()])
cl=[]
for I in (K.ideal(pi)**5,K.ideal(pq)**5,K.ideal(5)**2,K.ideal(2)**5):
    T=O.quotient(I,names='u')
    m=ZZ(I.norm()).isqrt() if I.norm()!=243 else 243
    Z=[T(O(x+y*w)) for y in range(int(I.norm()//m)) for x in range(m)]
    SQ={z**2 for z in Z}
    print('mod',I,'size',len(Z),'squares',len(SQ))
    assert len(set(Z))==I.norm()
    cl.append((T,SQ))
for h,(a,b) in enumerate([(A,B),(-2*A,A**2-4*B)]):
    gens=[K(-1),eps,pi,K(5)]+([pq] if h else [])
    deck={v:prod((g**i for g,i in zip(gens,v)),K(1)) for v in product(range(2),repeat=len(gens))}
    assert all((b/d).is_integral() for d in deck.values())
    if h:
        for sigma in K.embeddings(AA):
            assert sigma(a*a-4*b)<0
            deck={v:d for v,d in deck.items() if sigma(d)>0}
    print('model',h,'initial',len(deck))
    for T,SQ in cl:
        a0=T(O(a))
        def soluble(d):
            b0,d0=T(O(b/d)),T(O(d))
            return any((a0*z + d0*z*z+b0 in SQ or a0*z + b0*z*z+d0 in SQ) for z in SQ)
        deck={v:d for v,d in deck.items() if soluble(d)}
        print('after',T,'count',len(deck),deck)
    assert len(deck)==2 and all(d.is_square() or (d/b).is_square() for d in deck.values())
