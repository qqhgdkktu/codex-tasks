#!/usr/bin/env python3
"""Finite checks for the coset estimate and the exact boundary correction."""
from math import isqrt, prod
from collections import Counter
import sys
if not __debug__:
    raise SystemExit('Enable assertions')


def at_prime(p):
    sq={x*x%p for x in range(1,p)}
    def add(Q,R):
        if Q is None:
            return R
        if R is None:
            return Q
        x,y=Q
        t,u=R
        if x==t:
            if (y+u)%p==0:
                return None
            m=(3*x*x+1202*x-4469256)*pow(2*y,-1,p)
        else:
            m=(y-u)*pow(x-t,-1,p)
        xx=(m*m-601-x-t)%p
        return xx,(m*(x-xx)-y)%p
    def sign(Q):
        if Q is None:
            return 1
        x=Q[0]
        if x==0:
            return 0
        return 1 if x in sq else -1
    P=(0,53460%p)
    S=(1296%p,15876%p)
    R=add(P,P)
    assert R is None or R[0]!=S[0]
    assert 825%p in sq
    assert add(S,add(S,S)) is None
    h=None; N=W=r=0; found=False; sums=[0]*8
    while True:
        r+=1
        assert r<=p+1+isqrt(4*p)
        if h==S:
            found=True
        Q=add(P,h)
        U=add(Q,S)
        V=add(U,S)
        labels=list(map(sign,(Q,U,V)))
        assert labels.count(0)<=1
        N+=int(min(labels)>=0)
        W+=prod(1+x for x in labels)
        for mask in range(8):
            sums[mask]+=prod(x for i,x in enumerate(labels) if (mask>>i)&1)
        h=add(h,R)
        if h is None:
            break
    assert W==sum(sums) and sums[0]==r
    for mask,s in enumerate(sums[1:],1):
        assert s*s<=4*mask.bit_count()**2*p
    C=(3 if found else 1) if (-2%p in sq and 13%p in sq) else 0
    assert 8*N==W+8*C
    assert (8*(N-C)-r)**2<=576*p
    return r,N,C


if __name__=='__main__':
    high=int(sys.argv[1]) if len(sys.argv)>1 else 5000
    counts=Counter()
    for p in range(13,high+1,2):
        if any(p%d==0 for d in range(2,isqrt(p)+1)):
            continue
        if any(pow(x,(p-1)//2,p)!=1 for x in (-3,-11)):
            continue
        r,N,C=at_prime(p)
        if counts[C]==0 or p==181:
            print('p r N C',p,r,N,C)
        counts[C]+=1
    print('Primes',sum(counts.values()),'by correction',counts)
