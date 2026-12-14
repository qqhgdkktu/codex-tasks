"""Numerator, branch divisors and Mobius symmetries. Standard-library tests.
The modulus is conditional on the lift certificate. Replay lift3.txt separately.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations
from hashlib import sha256
from math import gcd, isqrt, lcm, prod
from replay import T, a,b,c,d, rows, here, size

if not __debug__:
    raise RuntimeError("Enable assertions")

A,B,C = 601,-4469256,2857971600
P,S = (Q(0),Q(53460)), (Q(1296),Q(15876))
L = 130468


def mul(n,P,p=None):
    def div(x,y):
        return x/y if p is None else x*pow(y,-1,p)%p
    def add(T,U):
        if T is None:return U
        if U is None:return T
        x,y=T
        u,v=U
        if x==u:
            if y+v==0 or (p and (y+v)%p==0):return None
            m=div(3*x*x+2*A*x+B,2*y)
        else:m=div(y-v,x-u)
        w=m*m-A-x-u
        z=m*(x-w)-y
        return (w,z) if p is None else (w%p,z%p)
    q=None
    for bit in bin(n)[2:]:
        q=add(q,q)
        if bit=="1":q=add(q,P)
    return q


def vp(x,p):
    assert x
    if isinstance(x,Q):
        return vp(x.numerator,p)-vp(x.denominator,p)
    k=0
    while x%p==0:k,x=k+1,x//p
    return k


def check_divisor():
    M=12*prod(q for q,_ in rows(3))
    assert size(3,M)==10446
    pairs=[tuple(map(int,s.split())) for s in (here/"periods.txt").read_text().splitlines()]
    primes=[p for p in range(2,L+1) if all(p%q for q in range(2,isqrt(p)+1))]
    assert [p for p,r in pairs]==primes[5:]
    D=1
    for p,r in [(2,3),(3,12),(5,2),(7,6),(11,4)]+pairs:
        assert r>0 and M%r==0
        if p<13:
            x,y=mul(r,P)
            s=-vp(x,p)//2
            assert s>=1 and vp(x,p)==-2*s and vp(y,p)==-3*s
        else:
            assert len({u%p for u in (-2673,972,1100)})==3
            assert mul(r,(0,53460%p),p) is None
            s=1
        e=s+vp(M//r,p)
        bound=min(vp(B,p)+2*e,vp(2*C,p)+4*e,vp(106920,p)+e)-vp(1485,p)
        power=1
        while power*p<=L:power*=p
        assert p**bound>=power and bound>0
        D*=power
        if p<13:print("small prime, annihilator, initial depth, guaranteed valuation",p,r,s,bound)
    lo=D.bit_length()*30103//100000
    while 10**lo>D:lo-=1
    while 10**(lo+1)<=D:lo+=1
    assert 10**lo<=D<10**(lo+1)
    print("lcm limit, prime count, decimal digits",L,len(primes),lo+1)
    print("lcm SHA256 (ASCII hex, lowercase, no prefix or newline)",sha256(format(D,"x").encode()).hexdigest())


def check_shifts():
    assert all(y*y==prod(x-u for u in [-2673,972,1100]) for x,y in (P,S))
    assert mul(3,S) is None
    K=[prod(1-t/u for t in (a,b,c)) for u in d]
    for j,p in enumerate((163,83,113)):
        assert all(p%q for q in range(2,isqrt(p)+1))
        assert [pow(v.numerator*v.denominator,(p-1)//2,p) for v in K]==[p-1 if i==j else 1 for i in range(3)]
    for v in d:
        x=-1485/v
        y2=x**3+A*x**2+B*x+C
        assert y2==C*prod(1-t/v for t in (a,b,c)) and y2
        xx=(3*x*x+2*A*x+B)**2/(4*y2)-A-2*x
        assert xx not in (-2673,972,1100)
    print("Three independent quadratic branch fields. No branch point killed by four.")


def stabilizer(pts):
    # For any possible images of the first three branch values,
    # compare all normalized cross-ratios, without numeric approximation.
    def normalized(triple):
        x,y,z=triple
        return {None if t==z else (t-x)*(y-z)/((t-z)*(y-x)) for t in pts}
    target=normalized(pts[:3])
    return [s for s in permutations(pts,3) if normalized(s)==target]


def check_symmetry():
    for n in (4,5,6):
        tests=0
        for subset in combinations(T,n):
            vals=(Q(0),)+subset
            assert stabilizer(vals)==[vals[:3]]
            tests+=1
        print("Trivial stabilizer, equations and subsets",n,tests)


if __name__=="__main__":
    check_divisor()
    check_shifts()
    check_symmetry()
