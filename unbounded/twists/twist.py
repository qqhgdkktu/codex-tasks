"""Elementary split elliptic 2-descent for a new entry of fixed square class."""
from fractions import Fraction as Q
from functools import lru_cache as memo
from itertools import combinations,product
from math import gcd,lcm,isqrt,prod
import collections,sys
from residues import T, FORCE

def basis(v):
    b={}
    for t in v:
        while t:
            i=t.bit_length()-1
            if i not in b:
                b[i]=t
                break
            t^=b[i]
    return b

def valuation(a,p):
    assert a
    v=0
    while a%p==0:v+=1; a//=p
    return v,a

@memo(None)
def char(a,p):
    if not p:return int(a<0)
    v,u=valuation(a,p)
    if p==2:return (v&1) | (2 if u%4==3 else 0) | (4 if u%8 in (3,5) else 0)
    return (v&1) | (0 if pow(u%p,(p-1)//2,p)==1 else 2)

def rep(p,k):
    if not p:return (-1)**k
    if p==2:return (2 if k&1 else 1)*(-1 if k&2 else 1)*(5 if k&4 else 1)
    u=1
    while char(u,p)!=(k&2):u+=1
    return u*(p if k&1 else 1)
def dim(p):return 1 if not p else 3 if p==2 else 2

def points(R,p):
    yield from R
    if not p:return
    if p==2:
        for i in [1,3,5,7]:yield Q(i,4)
    h=max(valuation(b-a,p)[0] for a,b in combinations(R,2))
    for j in range(h+4):
        for i in range(1,65):
            if i%p:
                for r in R:yield r+p**j*i

@memo(None)
def image(R,p,k):
    d=rep(p,k)
    assert char(d,p)==k
    R=tuple(d*t for t in R)
    m=dim(p)
    B=[]
    for a in points(R,p):
        c=[a.numerator-r*a.denominator for r in R]
        if 0 in c:c[c.index(0)]=prod(t for t in c if t)
        if char(prod(c),p):continue
        row=char(c[0],p)+(char(c[1],p)<<m)
        if len(basis(B+[row]))>len(B):B.append(row)
        if len(B)==m:
            dual=[s for s in range(1,1<<(2*m)) if all((t&s).bit_count()%2==0 for t in B)]
            return tuple(basis(dual).values())
    raise ArithmeticError((R,p,k,B))

@memo(None)
def factor(n):
    n=abs(n);assert n
    if n>10**10:
        from cypari2 import Pari
        return frozenset(map(int,Pari().factor(n)[0]))
    d=2;out=[]
    while d*d<=n:
        if n%d==0:
            out.append(d)
            _,n=valuation(n,d)
        d=3 if d==2 else d+2
    if n>1:out.append(n)
    return frozenset(out)

@memo(None)
def model(I):
    a,b,c=I
    q=lcm(*(x.denominator for x in I))
    R=[0,int(q*q*(a-b)),int(q*q*(a-c))]
    s=prod(p**(valuation(gcd(*R),p)[0]//2) for p in factor(gcd(*R)))
    R=tuple(x//(s*s) for x in R)
    S={2}
    for x,y in combinations(R,2):S.update(factor(x-y))
    return R,frozenset(S)

@memo(None)
def at(p,Z):
    m=dim(p)
    return [sum(1<<j for j,z in enumerate(Z) if char(z,p)>>a&1) for a in range(m)]

def bound(I,D):
    R,S=model(I)
    Z=(-1,*sorted(S|factor(D)))
    rows=[]
    for p in (0,*Z[1:]):
        cols=at(p,Z)
        maps=cols+[c<<len(Z) for c in cols]
        for x in image(R,p,char(D,p)):
            a=0
            for j,u in enumerate(maps):
                if x>>j&1:a^=u
            rows.append(a)
    k=2*len(Z)-len(basis(rows))-2
    assert k>=0
    return k

def testpool(A,pr):
    cnt=collections.Counter()
    failed=[]
    Ilist=sorted(combinations(range(7),3),key=lambda I:len(model(tuple(A[j] for j in I))[1]))
    for es in product((0,1),repeat=len(pr)):
        D=prod(p for p,e in zip(pr,es) if e)
        for i,I in enumerate(Ilist):
            r=bound(tuple(A[j] for j in I),D)
            if r==0:
                cnt[I]+=1;break
        else:failed.append(D)
    print(sum(cnt.values()),cnt)
    print('fail',len(failed),failed[:15])
    return failed
if __name__=='__main__':
    assert __debug__
    for v in T:
        for w in (0,*T):
            if v!=w:
                factor((v-w).numerator)
                factor((v-w).denominator)
    testpool((Q(0),*T),(-1,5,*FORCE))
