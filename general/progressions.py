"""Exclude fixed geometric ratios at all centre heights by elliptic quotients."""
from descent import Q,primes,require,bound,Path,sys,json
from math import gcd,isqrt
from collections import Counter
from functools import lru_cache

@lru_cache(maxsize=25000)
def support(n):
    n=abs(n)
    require(n>0,'singular factor')
    out=[]
    k=2
    while k*k<=n:
        if n%k==0:
            out.append(k)
            while n%k==0:n//=k
        k=3 if k==2 else k+2
    if n!=1:out.append(n)
    return out

@lru_cache(maxsize=None)
def square_set(p):
    return {i*i%p for i in range(p)}

def test(q,i,h):
    ns=[n for n in range(-5,6-h) if (n-i)%2==0]
    if not ns:return
    g=0
    for p in primes(131):
        if p==2 or q.numerator*q.denominator%p==0:continue
        r=q.numerator*pow(q.denominator,-1,p)%p
        if pow(r,h,p)==1:continue
        a,b=pow(r,i,p),pow(r,i+h,p)
        sq=square_set(p)
        npts=1
        for t in range(p):
            x=t*(t+a)*(t+b)%p
            npts+=int(x==0)+2*int(x!=0 and x in sq)
        g=gcd(g,npts)
        if g<4+2*len(ns):return 'order',p
        # A nonbranch torsion point cannot reduce to a branch or infinity
        # at a good odd prime. Thus the original B is a p-adic unit.
        powers={n:pow(r,n,p) for n in range(-5,6)}
        def fails(t):
            seen=set()
            for n,power in powers.items():
                z=(1+t*power)%p
                if z:seen.add(z in sq)
                if len(seen)==2:return True
            return any((1+t*powers[k])%p==0 for n in ns for k in (n,n+h))
        if all(fails(t) for t in sq if t):return 'residue',p

def solve(q):
    for h in range(1,11):
        for i in range(2):
            witness=test(q,i,h)
            if witness is None:continue
            e=(Q(0),-q**i,-q**(i+h))
            try:upper=bound(e,support)
            except ValueError as ex:
                if 'local basis' in str(ex):continue
                raise
            require(upper>=0,'upper')
            if upper==0:return [i,h,*witness]
    return None

def run(H,out):
    results={}
    for m in range(2,H+1):
        for n in range(1,m):
            if gcd(m,n)!=1:continue
            for sign in (-1,1):
                q=Q(sign*m,n)
                results[str(q)]=solve(q)
        if m%5==0 or m==H:
            print(m,len(results),sum(r is None for r in results.values()),Counter(r[1] for r in results.values() if r),flush=True)
            out.write_text(json.dumps(results,indent=2)+'\n')
    print('unresolved',list(t for t,x in results.items() if not x)[:35])
if __name__=='__main__':run(int(sys.argv[1]),Path(sys.argv[2]))
