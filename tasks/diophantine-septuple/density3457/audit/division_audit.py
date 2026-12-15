#!/usr/bin/env python3
"""Independent SageMath checks of necessary tests for denominator primes.

The subgroup and field arguments are mathematical inputs. This file checks
identities, small sieves, an independence computation and finite examples.
"""
from itertools import product
from collections import Counter
from sage.all import (EllipticCurve, GF, QQ, ZZ, PolynomialRing, kronecker,
                      matrix, polygen, prime_range, prod, vector)
from sage.version import version

if not __debug__:
    raise SystemExit('Enable assertions')

E = EllipticCurve([0,601,0,-4469256,53460**2])
P = E(0,53460)
S = E(1296,15876)


def initial_sieve():
    # m,j,n vary over a common period 12 for these four primes.
    possible=set(product(range(1,12,2),range(3),range(1,12,2)))
    for p in (103,199,13,23):
        K=GF(p)
        F=E.change_ring(K)
        V,T=F(P),F(S)
        assert not 12*V and T.order()==3
        def coord(Q):
            return (Q[0],K(1)) if Q else (K(1),K(0))
        def admissible(m,j,n):
            x,z=coord(m*V+j*T)
            for i in range(3):
                y,w=coord(n*V+i*T)
                if not (x*y+1485**2*z*w).is_square():
                    return False
            return True
        possible={v for v in possible if admissible(*v)}
        print('sieve',p,V.order(),len(possible))
    assert possible==set(product((1,11),(0,),range(1,12,2)))
    R=12*P
    t=-R[0]/R[1]
    assert [t.valuation(p) for p in (2,3,5)]==[3,2,1]
    assert (P+R)[0]==-4469256/R[0]+2*53460**2/R[0]**2+2*53460/(t*R[0])
    print('depths', [t.valuation(p) for p in (2,3,5)])


def tangent_symbol():
    F=PolynomialRing(QQ,'m,h')
    m,h=F.gens()
    x=polygen(F)
    cubic=(x+2673)*(x-972)*(x-1100)
    tangent=15876+67*(x-1296)
    assert cubic-tangent**2==(x-1296)**3
    assert P[1]-tangent(0)==2**9*3**5
    line=m*(x-1296)+15876+h
    assert (cubic-line**2).resultant(line-tangent)==h**3
    print('tangent and generic line identities passed')


def fourth_power_test():
    # The five nontrivial ratios, followed by the four auxiliary classes.
    T=[-QQ(55)/36,-QQ(27)/20]+[(5*P+j*S)[0]/1485 for j in range(3)]
    classes=[t*9/5 for t in T]+[QQ(d) for d in (5,77,2,-1)]
    for mask in range(1,512):
        assert not prod(t for j,t in enumerate(classes) if mask>>j&1).is_square()
    print('S3457: independent ratios and four auxiliary classes')
    def mat(a,b,u,v):
        return matrix(GF(2),[[a+b,a],[a+v,a+v+u]])
    matrices=[mat(*bits) for bits in product(range(2),repeat=4)]
    assert len({tuple(M.list()) for M in matrices})==16
    ranks=Counter(M.rank() for M in matrices)
    assert ranks=={0:1,1:9,2:6}
    assert sum(2**M.rank() for M in matrices)==43
    print('matrix ranks',ranks)
    checked=0
    for p in prime_range(13,10001):
        if kronecker(-3,p)!=1 or kronecker(-11,p)!=1:
            continue
        K=GF(p)
        F=E.change_ring(K)
        U=F(P)
        A=K(-3).sqrt(); B=K(-11).sqrt()
        r,s,t=9*A*B,18*A,10*B
        x=r*s+s*t+r*t
        assert (2*F.lift_x(x))[0]==0
        assert x+2673==(r+s)*(r+t) and x-972==(r+s)*(s+t)
        M=mat(*(int(not K(d).is_square()) for d in (5,77,2,-1)))
        w=vector(GF(2),[int(not (x-z).is_square()) for z in (-2673,972)])
        result=w in M.column_space()
        assert result==bool(U.division_points(4))
        checked+=1
        if p in (67,181,1321,1621,6703):
            assert all(t.valuation(p)==0 and K(t).is_square() for t in classes[:5])
            print('p, cube residue, order, 4-divisible',p,K(3)**((p-1)//3),U.order(),result)
    assert checked==300
    print('four-division comparisons',checked)


if __name__=='__main__':
    print('SageMath',version)
    initial_sieve()
    tangent_symbol()
    fourth_power_test()
