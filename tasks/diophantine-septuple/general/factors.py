"""Seventeen explicit elliptic factors. Plain Python checks point certificates."""
from data import Q,root,require
from itertools import combinations
from math import prod
from pathlib import Path
import json,sys

values=tuple(map(Q,json.loads(Path(__file__).with_name('38081.json').read_text())))
core=values[:5]
b=values[-1]

def curves():
    # Return the three roots of a monic cubic and some marked points.
    for size in (3,4):
        for I in combinations(range(5),size):
            q=[core[i] for i in I]
            d=q.pop() if size==4 else Q(0)
            s=[x-d for x in q]
            c=prod(s)
            e=tuple(-c/x for x in s)
            pts=[]
            for t in (Q(0),b)+tuple(x for x in core if x not in [core[i] for i in I]):
                if 1+d*t==0:continue
                z=t/(1+d*t)
                y=root(prod(1+x*z for x in s))
                require(y is not None,('known point',I,t))
                pts.append((c*z,c*y))
            yield str(sum(1<<i for i in I)),e,pts
    # Degree-two involution of the product curve of all five entries.
    c=core[-1]
    require(tuple((c-x)/(1+b*x) for x in core)==(core[1],core[0],core[3],core[2],Q(0)),'permutation')
    k=root(1+b*c)
    lp,lm=(-1+k)/c,(-1-k)/c
    A,B,C,D,G=[(1+x*lp)/(1+x*lm) for x in core]
    require((B,D,G)==(-A,-C,-1),'branch points')
    d=prod(1+x*lm for x in core)
    z=lp/lm
    w=(z-1)**3
    yield '+',(d*A*A,d*C*C,d),[(d*z*z,d*w)]
    l=-d*A*A*C*C
    yield '-',(l/(A*A),l/(C*C),l),[(l/(z*z),l*w/(z**3))]

def columns(e,p):
    x,y=p
    require(prod(x-a for a in e)==y*y,'point off the curve')
    return [x-a if x!=a else prod(a-r for r in e if r!=a) for a in e]

def primes(n):
    from math import isqrt
    return [q for q in range(2,n) if all(q%i for i in range(2,isqrt(q)+1))]

def bits(columns,ps):
    # Sign, parity of valuation and quadratic residue of the unit part.
    k=0
    for v in columns:
        require(v!=0,'Kummer zero coordinate')
        k=2*k+int(v<0)
        for p in ps:
            n=abs(v.numerator*v.denominator)
            while n%(p*p)==0:n//=p*p
            k=2*k+int(n%p==0)
            if n%p==0:n//=p
            if p>2:k=2*k+int(pow(n,(p-1)//2,p)==p-1)
    return k

def dimension(e,points):
    basis={}
    ps=primes(127)
    for pt in [(a,Q(0)) for a in e]+points:
        w=bits(columns(e,pt),ps)
        while w:
            j=w.bit_length()
            if j not in basis:
                basis[j]=w
                break
            w^=basis[j]
    return len(basis)

def certify(path):
    supplied=json.loads(Path(path).read_text())
    total=0
    for label,e,pts in curves():
        require(len(set(e))==3,'singular cubic')
        rec=supplied[label]
        extra=[tuple(map(Q,pt)) for pt in rec['witnesses']]
        lb=max(0,dimension(e,pts+extra)-2)
        require(lb==rec['lower'],'lower bound changed')
        print(label,'Kummer lower bound',lb,'PARI interval',rec['pari'])
        total+=lb
    print('sum of certified rank lower bounds',total)

if __name__=='__main__':certify(sys.argv[1])
