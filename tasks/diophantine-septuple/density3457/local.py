"""Exact denominator lifts and the finite support of S3457. Standard library only."""
from functools import cache
from math import isqrt
from fractions import Fraction
from indices import count
from seventh import H, data

if not __debug__:
    raise SystemExit("Assertions required")

def dies_mod_p2(p,r):
    # Evaluate the division polynomial psi_(2r)(0,53460) modulo p^2.
    # This point is not two-torsion modulo any eligible prime.
    M=p*p
    a,b,c=601,-4469256,2857971600
    b4,b6,b8=2*b,4*c,4*a*c-b*b
    v=2*53460
    assert b6==v*v and v%p
    first=[0,1,v,b8,v*(b4*b8-b6*b6)]
    @cache
    def psi(k):
        if k<5:
            return first[k]%M
        m=k//2
        if k%2:
            t=psi(m+2)*psi(m)**3-psi(m-1)*psi(m+1)**3
        else:
            t=psi(m)*pow(v,-1,M)*(psi(m+2)*psi(m-1)**2-psi(m-2)*psi(m+1)**2)
        return t%M
    assert psi(2*r)%p==0
    return psi(2*r)==0

def lifts():
    records=[]
    for p in range(13,10001,6):
        if pow(p,5,11)!=1 or any(p%i==0 for i in range(2,isqrt(p)+1)):
            continue
        r,N,eta,sums=count(p)
        fixed=dies_mod_p2(p,r)
        total=p*N-(0 if fixed else 2*eta*(p-1))
        assert 0<=total<=p*r
        records.append((p,r,N,eta,int(fixed),total))
    exceptional=[row[0] for row in records if row[4]]
    print("Lifted counts, eligible primes:",len(records),"[2r]P = O mod p^2:",exceptional)
    for row in records:
        if row[0] in (31,181,859,1609,2011) or row[4] or row[-1]==0:
            print("p r N eta fixed L:",*row)
    assert len(records)==300 and not exceptional
    assert [row[0] for row in records if row[-1]==0]==[103,223,463,631,643,1303,2203,2311,3529]
    assert [row[-1] for row in records if row[0] in (31,181,859,1609,2011)]==[93,2715,7737,1611,6039]
    return records

def support():
    T,_=data()
    T=T[1:]
    S=sorted(set.union(*(H.factors(a.numerator*a.denominator) for a in T)))
    def label(a,p):
        n,u=H.split(a.numerator,p)
        m,v=H.split(a.denominator,p)
        return n-m,pow(u*v,(p-1)//2,p)==1
    selected=[]
    for p in S:
        if p<7:
            continue
        c=[label(a/Fraction(5,9),p) for a in T]
        if all(s for v,s in c if v==0):
            selected.append((p,tuple((v,s) for v,s in c if v)))
    print("Support primes >= 7:",len([p for p in S if p>=7]))
    print("Unit test, nonunit valuations and unit characters:", selected)
    poles=[367,8677,12343,1056169,2411342179]
    assert selected==sorted([(p,((-2,True),)) for p in poles]+[(2011,((1,False),))])
    # At the small primes use the indicated anchor itself as witness.
    for p,a,e in [(2,Fraction(-55,36),2),(3,Fraction(5,9),2),(5,Fraction(-27,20),1)]:
        assert label(a,p)[0]==-e and a in T
        for b in T:
            t=1+a*b
            assert not t or H.local_square(t.numerator*t.denominator,p)
    print("Small-prime witnesses checked")

if __name__=="__main__":
    support()
    lifts()
