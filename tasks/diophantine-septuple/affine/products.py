"""Finite certificates for products involving an arbitrary seventh entry."""
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt
from hashlib import sha256
from collections import Counter
from itertools import combinations
import csv

HERE = Path(__file__).resolve().parent
SRC = HERE.parent/'last-pair/tables/screen.csv'
if not __debug__:
    raise RuntimeError('Enable assertions')


def root(q):
    if q<0:
        return None
    r = isqrt(q.numerator*q.denominator)
    return Q(r,q.denominator) if r*r==q.numerator*q.denominator else None


def torsion(z,w):
    if z+w==1 or abs(z-w)==1:
        return 3
    if z*z+w*w==1 or abs(z*z-w*w)==1:
        return 4
    return 0


def blockers(z):
    yield z+1
    yield abs(z-1)
    for h in (1+z*z,abs(1-z*z)):
        s = root(h)
        if s is not None:
            yield s


def mixed(T,P,Z):
    # A new product is -1, repeats an old value, or is a torsion neighbour.
    values = {-1,*P}
    for z in Z:
        for w in blockers(z):
            if w and w!=1:
                values.add(1/(w*w)-1)
    assert 0 not in values
    for a in T:
        for value in values:
            x = value/a
            if x not in T and all(root(1+x*b) is not None for b in T if b!=a):
                raise ArithmeticError(('candidate',T,x))
    return len(values)*6


def new_pair(T):
    # A p-adic pole is impossible in each event polynomial at a unit prime.
    pending = set(combinations(range(6),2))
    used = []
    for p in range(5,1500,2):
        if any(p%d==0 for d in range(2,isqrt(p)+1)):
            continue
        if any((v.numerator*v.denominator)%p==0 for v in T):
            continue
        R = [a.numerator*pow(a.denominator,-1,p)%p for a in T]
        sq = {j*j%p for j in range(p)}
        remain = set()
        for x in range(1,p):
            if not all((1+x*a)%p in sq for a in R):
                continue
            for i,j in pending:
                u,v = R[i]*x%p,R[j]*x%p
                z = u*v%p
                if ((1-z)*((1-z)**2-4*(1+u)*(1+v))*(1+2*u+z)*(1+2*v+z))%p==0:
                    remain.add((i,j))
        if pending != remain:
            used.append(p)
        if not remain:
            return tuple(used)
        pending = remain
    raise ArithmeticError(('unresolved',T,pending))


def run():
    assert sha256(SRC.read_bytes()).hexdigest()=='c744cfa36006fcf6364039c704e44a83ff2f8f9d7917a66e64fb0b53966330d7'
    counts = Counter()
    nums = Counter()
    case = None
    largest = 0
    checks = 0
    seen = set()
    with SRC.open(newline='') as f:
        for r in csv.DictReader(f):
            T = tuple(map(Q,r['canonical_values'].split()))
            assert len(T)==len(set(T))==6 and 0 not in T
            key = min(tuple(sorted(T)),tuple(sorted(-u for u in T)))
            assert key not in seen
            seen.add(key)
            P = {a*b for a,b in combinations(T,2)}
            assert len(P)==15
            roots = [root(1+v) for v in P]
            assert None not in roots
            Z = [1/z for z in roots if z]
            old = Counter(torsion(z,w) for z,w in combinations(Z,2) if z.denominator==w.denominator)
            counts[len(Z),old[3],old[4]]+=1
            checks += mixed(T,P,Z)
            used = new_pair(T)
            nums[len(used)]+=1
            largest=max(largest,*used)
            if r['id']=='S3457':
                case=(len(Z),old[3],old[4],used)
            if len(seen)%1000==0:
                print(len(seen),'rows checked',flush=True)
    print('Old labels (positive radicands, order 3, order 4):',dict(counts))
    print('Mixed tests:',checks,'number of useful primes:',dict(nums),'largest:',largest)
    print('S3457:',case)
    assert len(seen)==4485
    assert case==(15,0,0,(43,47))
    assert counts=={(15,0,0):3407,(15,1,0):1076,(14,0,0):1,(15,0,3):1}
    assert checks==1236000 and largest==127


if __name__=='__main__':
    run()
