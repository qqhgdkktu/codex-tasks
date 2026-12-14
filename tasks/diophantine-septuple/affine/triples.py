"""Product triples on S3457. Integer polynomials, no computer algebra library."""
from fractions import Fraction as Q
from itertools import combinations
from math import gcd,lcm,isqrt
from collections import Counter
import csv
from products import SRC, root

if not __debug__:
    raise RuntimeError('Enable assertions')


def add(f,g,sign=1):
    a = [0]*max(len(f),len(g))
    for i,c in enumerate(f):
        a[i]+=c
    for i,c in enumerate(g):
        a[i]+=sign*c
    return tuple(a)


def mul(f,g):
    a = [0]*(len(f)+len(g)-1)
    for i,c in enumerate(f):
        for j,d in enumerate(g):
            a[i+j]+=c*d
    return tuple(a)


def primitive(poly):
    """Clear denominators and strip x factors only. The sought x is nonzero."""
    d = lcm(*(c.denominator for c in poly))
    a = [int(c*d) for c in poly]
    if not any(a):
        return ()
    while not a[-1]:
        a.pop()
    while not a[0]:
        a.pop(0)
    h = gcd(*a)
    return tuple(c//h for c in a)


def events(f,g,h):
    a,b,c = mul(g,h),mul(f,h),mul(f,g)
    t = add(add(a,b),c,-1)
    yield 3,primitive(add(mul(t,t),mul(a,b),-4))
    yield 4,primitive(t)
    yield 4,primitive(add(add(a,c),b,-1))
    yield 4,primitive(add(add(b,c),a,-1))


def reductions(T):
    for p in range(5,2000,2):
        if any(p%j==0 for j in range(2,isqrt(p)+1)):
            continue
        if any(t.denominator%p==0 for t in T):
            continue
        a = [t.numerator*pow(t.denominator,-1,p)%p for t in T]
        sq = {j*j%p for j in range(p)}
        sol = [x for x in range(p) if all((1+x*t)%p in sq for t in a)]
        yield p,sol


def avoids(f,p,sol):
    if not f or f[-1]%p==0:
        return False
    for x in sol:
        y = 0
        for c in reversed(f):
            y=(y*x+c)%p
        if y==0:
            return False
    return True


def run():
    with SRC.open(newline='') as stream:
        r, = (r for r in csv.DictReader(stream) if r['id']=='S3457')
    T = tuple(map(Q,r['canonical_values'].split()))
    U = [Q(0)]+[a*b for a,b in combinations(T,2)]
    assert len(set(U))==16 and all(root(1+u) for u in U)
    laws = [(1+u,) for u in U]+[(Q(1),a) for a in T]
    cases = Counter()
    pending = []
    for I in combinations(range(len(laws)),3):
        m = sum(i>=16 for i in I)
        for k,f in events(*(laws[i] for i in I)):
            if not f:
                assert (I,k)==((6,8,11),3)
                cases[m,k]+=1
                print('identity',I,m,k)
            elif m:
                pending.append((I,k,f))
            else:
                assert len(f)==1
    print('Identities:',dict(cases),'polynomial tests:',len(pending))
    used=[]
    for p,sol in reductions(T):
        rest=[row for row in pending if not avoids(row[2],p,sol)]
        if len(rest)<len(pending):
            used.append((p,len(pending)-len(rest)))
        pending=rest
        if not pending:
            break
    print('Prime and number of events excluded:',used)
    print('Unresolved:',len(pending),[(I,k) for I,k,f in pending[:10]])
    assert not pending and cases=={(0,3):1}
    assert sum(n for _,n in used)==3920 and used[-1][0]==61


if __name__=='__main__':
    run()
