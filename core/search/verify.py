"""Standard-library replay, using only bank.csv and the relation certificate.

Usage: python3 verify.py /path/to/bank.csv relations.jsonl [directions.jsonl]
Run without -O. This file imports none of the search code.
"""
from collections import Counter
import csv
from fractions import Fraction as F
import hashlib
from itertools import combinations
import json
from math import isqrt, prod
from pathlib import Path
import sys

DIGEST='042b247765b5ac8fcd700e229efe419acd5bd25630eec10cb53f4dc3c9451adc'

def sq(q):
    return q>=0 and isqrt(q.numerator)**2==q.numerator and isqrt(q.denominator)**2==q.denominator

def rt(q):
    assert sq(q)
    return F(isqrt(q.numerator),isqrt(q.denominator))

def determinant(A):
    if not A:return 1
    return sum((-1)**i*x*determinant([r[:i]+r[i+1:] for r in A[1:]]) for i,x in enumerate(A[0]) if x)

def independent(A,p):
    return any(determinant([[r[i] for i in cols] for r in A])%p for cols in combinations(range(6),len(A)))

def combine(U,V,roots,p=None):
    if U is None:return V
    if V is None:return U
    x,y=U; w,z=V
    def normalize(x):
        return x%p if p else x
    def quotient(a,b):
        return a*pow(b,-1,p)%p if p else a/b
    if w==x:
        if not normalize(y+z):return None
        a,b,c=roots
        slope=quotient((x+a)*(x+b)+(x+a)*(x+c)+(x+b)*(x+c),2*y)
    else:
        slope=quotient(y-z,x-w)
    t=normalize(slope**2-sum(roots)-x-w)
    return t,normalize(slope*(w-t)-z)

def reduction(roots,V,p,prime_to_three=False):
    assert p>=5 and all(p%d for d in range(2,isqrt(p)+1))
    def red(q):
        return q.numerator*pow(q.denominator,-1,p)%p
    d=tuple(map(red,roots))
    assert len(set(d))==3
    a,b,c=d
    mult=Counter(x*x%p for x in range(p))
    n=1+sum(mult[(x+a)*(x+b)*(x+c)%p] for x in range(p))
    if prime_to_three:
        assert n%3
        return
    assert n%3==0 and n%9
    vec=[]
    for X,Y in V:
        P=red(X),red(Y)
        assert (P[1]**2-prod(P[0]+u for u in d))%p==0
        T=None
        for bit in bin(n//3)[2:]:
            T=combine(T,T,d,p)
            if bit=='1':T=combine(T,P,d,p)
        if T:
            assert T[1] and combine(T,T,d,p)==(T[0],p-T[1])
        vec.append(T)
    assert len({T[0] for T in vec if T})==1
    # In a cyclic subgroup of order three the nonzero points are opposite.
    return [0 if T is None else 1 if 2*T[1]<p else -1 for T in vec]

def relation(r,V,d):
    assert len(r)==6 and all(type(m) is int for m in r)
    W=None
    for m,(x,y) in zip(r,V):
        for j in range(abs(m)):W=combine(W,(x,y if m>0 else -y),d)
    assert W is None

def rank_check(g,d,V):
    reduction(d,V,g['p0'],True)
    R=[reduction(d,V,p) for p in g['ps']]
    assert len(R)==g['rank'] and independent(R,3)
    B=g['basis']
    assert len(B)+len(R)==6 and independent(B,2)
    for r in B:relation(r,V,d)

def mod3rank(matrix):
    rows=[list(r) for r in matrix]
    pivot=0
    for j in range(len(rows[0])):
        i=next((k for k in range(pivot,len(rows)) if rows[k][j]%3),None)
        if i is None:continue
        rows[pivot],rows[i]=rows[i],rows[pivot]
        r=rows[pivot]
        for k in range(pivot+1,len(rows)):
            s=rows[k]
            rows[k]=[(x*r[j]-y*s[j])%3 for x,y in zip(s,r)]
        pivot+=1
    return pivot

def replay(bank,logs,directions=None):
    extra={}
    if directions:
        for record in map(json.loads,directions.read_text().splitlines()):
            key=record['name'],record['triple']
            assert key not in extra
            extra[key]=record
    extensions=Counter()

    assert hashlib.sha256(bank.read_bytes()).hexdigest()==DIGEST
    data=iter(map(json.loads,logs.read_text().splitlines()))
    H=Counter();K=Counter();example=[];rest=[];half=[]
    with bank.open(newline='') as f:
        for record in csv.DictReader(f):
            v=list(map(F,record['entries_sorted'].split()))
            assert len(v)==len(set(v))==7 and 0 not in v
            failed=[(i,j) for i,j in combinations(range(7),2) if not sq(1+v[i]*v[j])]
            assert len(failed)==1
            pair=failed[0]
            base=[i for i in range(7) if i not in pair]
            for tr in combinations(base,3):
                order=[i for i in base if i not in tr]+list(pair)
                a,b,c=(v[i] for i in tr)
                k=a*b*c
                d=(b*c,c*a,a*b)
                V=[(F(0),k),(F(1),rt(prod(1+x for x in d)))]
                for i in order:
                    z=v[i]
                    V.append((k*z,k*rt(prod(1+x*z for x in (a,b,c)))))
                assert all(y*y==prod(x+u for u in d) for x,y in V)
                for pos in (4,5):
                    g=next(data)
                    key=record['id'],''.join(str(i+1) for i in tr),order[pos-2]+1
                    assert (g['name'],g['triple'],g['omitted'])==key
                    if pos==4:
                        rank_check(g,d,V)
                        old=g
                        H[g['rank']]+=1
                        if key[:2] in extra:
                            entry=extra.pop(key[:2])
                            W=[tuple(map(F,r)) for r in entry['extra']]
                            assert W and g['rank']==entry['rank']
                            assert all(y*y==prod(x+u for u in d) for x,y in W)
                            matrix=[reduction(d,V+W,p) for p in entry['primes']]
                            assert mod3rank(matrix)==g['rank']+len(W)
                            extensions[len(W)]+=1
                    else:
                        assert all(old[k]==g[k] for k in ('basis','ps','p0','rank'))
                    B=g['basis']; vrel=g['rel']; state=g['state'];K[state]+=1
                    if state=='independent':
                        assert vrel is None and all(r[pos]==0 for r in B)
                    else:
                        relation(vrel,V,d)
                        if state=='recover':
                            assert abs(vrel[pos])==1
                            rest.append(sum(map(abs,vrel))-1)
                            if g['name']=='AS086':example.append(key[1:])
                        else:
                            assert state=='halve' and abs(vrel[pos])==2
                            assert all(r[pos]%2==0 for r in B)
                            half.append(key)
    assert next(data,None) is None
    assert not extra
    if directions:print('additional independent directions',dict(sorted(extensions.items())))
    print('ranks',dict(sorted(H.items())))
    print('removals',dict(sorted(K.items())))
    print('halves',half)
    print('AS086 integral recoveries',example)
    print('coefficient norms for recovery witnesses',dict(sorted(Counter(rest).items())))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    replay(*map(Path,sys.argv[1:]))
