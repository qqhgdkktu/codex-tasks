"""Fixed-prime index counts for the second theorem."""
from orbit import elliptic
from math import isqrt, gcd

def count(p):
    assert p%3==1 and pow(p,5,11)==1 and p>11
    rows=elliptic(p)
    k=len(rows[0])
    r=k//gcd(k,2)
    sq={x*x%p for x in range(1,p)}
    assert 825%p in sq
    sig={0:0,**{x:1 if x in sq else -1 for x in range(1,p)}}
    corr=(3 if rows[1][0] in rows[0][::gcd(k,2)] else 1) if (-2%p in sq and 13%p in sq) else 0
    N=0
    loss=0
    sums=[0]*8
    for n in range(1,2*r,2):
        v=[1 if row[n%k] is None else sig[row[n%k][0]] for row in rows]
        if -1 not in v:
            N+=1
            loss+=v.count(0)
        terms=[1]
        for c in v:
            terms+=[a*c for a in terms]
        for j,t in enumerate(terms):
            sums[j]+=t
    assert loss==2*corr and 8*(N-corr)==sum(sums),(p,k,loss,corr,N,sums)
    assert all(t*t<=4*p*m.bit_count()**2 for m,t in enumerate(sums) if m)
    assert (8*(N-corr)-r)**2<=576*p
    return r,N,corr,sums

if __name__=="__main__":
    for p in (67,181,859,1609,100057,100153,100237):
        print(p,count(p))
    from audit.counts_audit import at_prime
    totals={0:0,1:0,3:0}
    for p in range(13,10001,6):
        if pow(p,5,11)!=1 or any(p%i==0 for i in range(2,isqrt(p)+1)):
            continue
        r,N,c,s=count(p)
        assert (r,N,c)==at_prime(p)
        totals[c]+=1
    assert totals=={0:230,1:27,3:43}
    print('Independent index counts',totals)
