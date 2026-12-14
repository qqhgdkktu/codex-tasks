"""Certified bounded search for the OUTSIDE triple of a four-cycle.
Standard Python, with optional gmpy2. Both signs of i^2-j^2 are included.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import gcd,isqrt
from pathlib import Path
import json
import sys
try:
    from gmpy2 import is_square
except ImportError:
    def is_square(n):
        return n>=0 and isqrt(n)**2==n

def check(ok,*msg):
    if not ok:
        raise ArithmeticError(msg)

def legs(H):
    for a in range(2,isqrt(H)+1):
        for b in range(1,a):
            if a*a+b*b<=H and gcd(a,b)==1 and (a+b)%2:
                yield tuple(sorted([a*a-b*b,2*a*b]))

def sf_divisors(n):
    v=[1]
    p=2
    while p*p<=n:
        if n%p==0:
            v+=[p*x for x in v]
            while n%p==0:
                n//=p
        p+=1
    if n>1:
        v+=[n*x for x in v]
    return v

def kernels(H):
    sf=list(range(2*H+1))
    for k in range(2,isqrt(2*H)+1):
        sq=k*k
        for n in range(sq,2*H+1,sq):
            while sf[n]%sq==0:
                sf[n]//=sq
    return sf

def params(m,n,i,j):
    s=Q(m*m,n*n)
    D=Q(i*i,j*j)
    L=Q(i*i,i*i-j*j)
    X=L-1+D*(s+1)**2/s
    check(X>0 and is_square(X.numerator) and is_square(X.denominator))
    p=Q(isqrt(X.numerator),isqrt(X.denominator))
    q=(D*(1+s)-1)/p
    r=(D*(1+1/s)-1)/p
    check(q*r==1/(L-1) and q*r*(p*p-p*(q+r)-2)==1)
    for x,y in combinations((p,q,r),2):
        v=1+x*y
        check(v>0 and is_square(v.numerator*v.denominator))
    return s,L,p,q,r

def sieve(H):
    idx=defaultdict(list)
    for m,n in legs(H):
        for w in sf_divisors(m*n):
            idx[w].append((m,n))
    sf=kernels(H)
    tested=0
    hits=[]
    count=0
    for a in range(2,H+1):
        for b in range(1,a):
            if gcd(a,b)!=1:
                continue
            count+=2
            # gcd(a-b,a+b) is 1 or 2. Remove the possible common 2.
            w=sf[a-b]*sf[a+b]
            if w%4==0:
                w//=4
            if w not in idx:
                continue
            d=a*a-b*b
            for m,n in idx[w]:
                B2=(m*n)**2
                C2=(m*m+n*n)**2
                for i,j,delta in ((a,b,d),(b,a,-d)):
                    tested+=1
                    u=delta*(j**4*B2+C2*i*i*delta)
                    if u>0 and is_square(u):
                        s,L,p,q,r=params(m,n,i,j)
                        if len({p,q,r})==3 and 0 not in (p,q,r):
                            hits.append([m,n,i,j])
    return {"limit":H,"pythagorean":len(idx[1]),"ordered_roots":count,
            "grid":len(idx[1])*count,"square_tests":tested,"hits":sorted(hits)}

def primes(bound):
    for p in range(3,bound+1,2):
        if all(p%d for d in range(3,isqrt(p)+1,2)):
            yield p

def local(s,L,p):
    def ok(x):
        return pow(x%p,(p-1)//2,p)!=p-1  # includes 0
    def red(x):
        return x.numerator*pow(x.denominator,-1,p)%p
    if any(x.denominator%p==0 for x in (s,L,1/s)):
        return None
    a,l,b=map(red,(s,L,1/s))
    if (a*b*l*(l-1)*(a*a-1)*(l+a)*(l+b)*(a+1))%p==0:
        return None
    h=l-1
    K=a+b+2
    def allowed(v):
        return all(ok(x) for x in (l*v,(l+b)*(v+b),(l+a)*(v+a),
                                   h*h+K-h*(v+pow(v,-1,p)-2)))
    if allowed(1):
        return None  # a nonunit parameter would force the other to reduce to 1
    pool=[v for v in range(1,p) if allowed(v)]
    if any((a*(x-1)**2*(y-1)**2-4*x*y*(a+1)**2)%p==0 for x in pool for y in pool):
        return None
    return pool

def classify(rows):
    for m,n,i,j in rows:
        s,L,p,q,r=params(m,n,i,j)
        for ell in primes(180):
            pool=local(s,L,ell)
            if pool is not None:
                yield {"row":[m,n,i,j],"prime":ell,"residues":pool}
                break
        else:
            yield {"row":[m,n,i,j],"prime":None}

def direct(H):
    return sorted([m,n,i,j] for m,n in legs(H)
                  for i in range(1,H+1) for j in range(1,H+1)
                  if gcd(i,j)==1 and i!=j
                  if (y:=(i*i-j*j)*(j**4*(m*n)**2+(m*m+n*n)**2*i*i*(i*i-j*j)))>0
                  and isqrt(y)**2==y)

def main(path,full):
    check(sieve(100)["hits"]==direct(100),"small unsieved control")
    if full:
        data=sieve(10000)
        data["obstructions"]=list(classify(data["hits"]))
        path.write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")
    else:
        data=json.loads(path.read_text())
        check(data["obstructions"]==list(classify(data["hits"])))
    missed=[r["row"]for r in data["obstructions"] if r["prime"] is None]
    check(missed==[[7,24,2,5],[720,1519,21,41]])
    check(data["limit"]==10000 and data["square_tests"]==146384640 and
          data["pythagorean"]==1593 and len(data["hits"])==22)
    print("Full sieve" if full else "Replay of listed obstructions only")
    for key in ("limit","pythagorean","ordered_roots","grid","square_tests"):
        print(key,data[key])
    for r in data["obstructions"]:
        print(*r["row"],"mod",r["prime"],r.get("residues","see rank_zero.py"))
    print("22 pivot triples, 20 local exclusions, 2 rank calculations required.")

if __name__=="__main__":
    main(Path(sys.argv[1]),sys.argv[2:]==["--full"])
