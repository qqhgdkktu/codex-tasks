"""Small exact elliptic group operations over Q for the extender search."""
import csv, hashlib, itertools, math
from pathlib import Path
import gmpy2
from gmpy2 import mpq as Q, is_square, isqrt

DATA=Path('.')
HASHES={'bank':'042b247765b5ac8fcd700e229efe419acd5bd25630eec10cb53f4dc3c9451adc',
        'census':'d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496'}

def rows(name,folder=DATA):
    path=folder/(name+'.csv')
    assert hashlib.sha256(path.read_bytes()).hexdigest()==HASHES[name]
    with path.open(newline='') as f:
        for record in csv.DictReader(f):
            v=tuple(map(Q,record['entries_sorted' if name=='bank' else 'entries'].split()))
            assert len(v)==len(set(v))==(7 if name=='bank' else 6) and 0 not in v
            fail=[(i,j) for i,j in itertools.combinations(range(len(v)),2) if not edge(v[i],v[j])]
            if name=='bank':
                assert len(fail)==1 and str(tuple(k+1 for k in fail[0])).replace(' ','')==record['failing_pair_1based']
            else: assert not fail
            yield record['id'],v,fail[0] if fail else ()

def edge(u,v):
    # For q=n/d, d>0, q in Q^2 iff nd in Z^2, even before reduction.
    d=u.denominator*v.denominator
    return is_square((d+u.numerator*v.numerator)*d)

def root(z):
    assert is_square(z.numerator) and is_square(z.denominator)
    return Q(isqrt(z.numerator),isqrt(z.denominator))

def neg(P):
    return None if P is None else (P[0],-P[1])

class Curve:
    def __init__(self,t):
        self.t=t
        a,b,c=t
        self.k=a*b*c
        self.d=(a*b,b*c,c*a)
        self.A=sum(self.d)
        self.B=self.k*sum(t)
        self.P=(Q(0),self.k)
        self.S=(Q(1),root(math.prod(1+x for x in self.d)))
    def point(self,z):
        return self.k*z,self.k*math.prod(root(1+x*z) for x in self.t)
    def add(self,P,R):
        if P is None: return R
        if R is None: return P
        x,y=P; u,v=R
        if x==u:
            if y+v==0: return None
            m=(3*x*x+2*self.A*x+self.B)/(2*y)
        else: m=(v-y)/(u-x)
        z=m*m-self.A-x-u
        return z,m*(x-z)-y
    def mul(self,m,P):
        if m<0: return self.mul(-m,neg(P))
        R=None
        while m:
            if m&1: R=self.add(R,P)
            m>>=1
            if m: P=self.add(P,P)
        return R

def trials(folder=DATA):
    for name,v,(i,j) in rows('bank',folder):
        for triple in itertools.combinations([k for k in range(7) if k not in (i,j)],3):
            idx=tuple(k for k in range(7) if k not in triple and k not in (i,j))+(i,j)
            C=Curve(tuple(v[k] for k in triple))
            pts=(C.P,C.S)+tuple(C.point(v[k]) for k in idx)
            yield name, ''.join(str(k+1) for k in triple), idx, C, pts
