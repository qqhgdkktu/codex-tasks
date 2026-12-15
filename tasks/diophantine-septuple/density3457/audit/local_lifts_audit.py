#!/usr/bin/env python3
"""Check the local test independently with Sage p-adic group arithmetic.

Run with a Python interpreter providing SageMath. No data files are read.
"""
from collections import Counter
from sage.all import EllipticCurve, GF, QQ, Qp, prime_range, kronecker
from sage.version import version

if not __debug__:
    raise SystemExit('Enable assertions')

E=EllipticCurve([0,601,0,-4469256,53460**2])
anchors=(-QQ(55)/36,-QQ(27)/20,QQ(5)/9)

def eligible(p):
    return all(kronecker(d,p)==1 for d in (-3,-11))

def formal_depth(p,r):
    # Work in the field Q_p. Test the depth of the local parameter -X/Y
    # directly, rather than evaluating any division polynomial.
    C=E.change_ring(Qp(p,prec=18))
    P=C(0,53460)
    R=(2*r)*P
    t=-R[0]/R[1]
    d=t.valuation()
    assert t.precision_absolute()>d and d>=1
    assert (R[0].valuation(),R[1].valuation())==(-2*d,-3*d)
    return int(d)

def finite_check(p):
    K=GF(p)
    F=E.change_ring(K)
    P=F(0,53460)
    S=F(1296,15876)
    r=int((2*P).order())
    good=[]; zero=[]; poles=[]
    for n in range(1,2*r,2):
        orbit=[n*P+j*S for j in range(3)]
        if all(not Q or (Q[0]/K(825)).is_square() for Q in orbit):
            good.append(n)
            if any(not Q for Q in orbit):
                poles.append(n)
            for j,Q in enumerate(orbit):
                if Q and Q[0]==0:
                    zero.append((n,j))
    # Enumerate every lift of every accepted zero by actual p-adic
    # scalar multiplication. Use n=1+2rp in place of the forbidden n=1.
    C=E.change_ring(Qp(p,prec=18))
    U=C(0,53460); T=C(1296,15876)
    lifts=[]
    for n,j in zero:
        for i in range(p):
            k=n+2*r*i
            m=k if k!=1 else k+2*r*p
            X=(m*U+j*T)[0]
            assert X.valuation()>=1 and X.precision_absolute()>=3
            if X.valuation()>=2:
                lifts.append(k)
                # Check that a denominator of valuation -2 can be realized.
                orbit=[(m*U+h*T)[0]/1485 for h in range(3)]
                Kp=C.base_ring()
                def passes(u):
                    x=Kp(u)**2/(anchors[2]*p**2)
                    return all((1+a*x).is_square() for a in list(anchors)+orbit)
                assert any(passes(u) for u in range(1,p))
    count=p*(len(good)-len(zero))+len(lifts)
    print('p r N zeros poles M L',p,r,len(good),len(zero),len(poles),2*r*p,count)
    print('  good',good,'zeros',zero,'poles',poles,'lifts',sorted(lifts))
    return r,len(good),len(zero),len(poles),count

def main():
    print('SageMath',version)
    for p,a in zip((2,3,5),(anchors[0],anchors[0],anchors[1])):
        x=Qp(p,prec=15)(a)
        assert all((1+x*b).is_square() for b in anchors)
        print('anchor',p,a,x.valuation())
    census=Counter()
    special=[]
    for p in prime_range(13,10001):
        if not eligible(p):
            continue
        F=E.change_ring(GF(p))
        r=int((2*F(0,53460)).order())
        depth=formal_depth(p,r)
        census[depth]+=1
        if depth>=2:
            special.append((p,r,depth))
    assert sum(census.values())==300
    print('Depth distribution',census,'special',special,flush=True)
    assert census=={1:300}
    for p,expected in [(31,(9,3,0,3,93)),(181,(51,15,0,3,2715)),(859,(105,15,6,3,7737))]:
        assert finite_check(p)==expected

if __name__=='__main__':
    main()
