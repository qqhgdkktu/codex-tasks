"""Count order-three orbit presentations in a supplied sextuple census."""
from fractions import Fraction as Q
import csv,sys
from itertools import combinations
from math import isqrt,prod
from collections import Counter,defaultdict

def square(x):
    return x>=0 and isqrt(x.numerator*x.denominator)**2==x.numerator*x.denominator

def regular(a,b,c,d,e):
    return (a*b*c*d*e+2*a*b*c+a+b+c-d-e)**2==4*(1+a*b)*(1+a*c)*(1+b*c)*(1+d*e)

def census(path):
    hits=defaultdict(list)
    stat=Counter()
    for row in csv.DictReader(open(path)):
        V=tuple(map(Q,row['entries'].split()))
        assert len(set(V))==6 and 0 not in V and all(square(1+t*u) for t,u in combinations(V,2))
        W=[t for t in V if regular(*(u for u in V if u!=t))]
        stat[len(W)]+=1
        for orbit in combinations(W,3):
            T=tuple(x for x in V if x not in orbit)
            a,b,c=T
            k=a*b*c
            A=a*b+b*c+a*c
            B=k*(a+b+c)
            pi=(1+a*b)*(1+a*c)*(1+b*c)
            assert pi and (3+2*A+B)**2==4*pi*(3+A)
            assert all(k*x!=1 for x in orbit)
            hits[T].append((row['id'],orbit))
    print('regular fifth multiplicity',sorted(stat.items()))
    print('distinct anchors',len(hits),'orbit records',sum(map(len,hits.values())))
    print('multiplicity per triple',sorted(Counter(map(len,hits.values())).items()))
    print('shared triples',[[str(t) for t in T]+[r[0] for r in rows] for T,rows in hits.items() if len(rows)>1][:10])
    return hits

if __name__=='__main__':census(sys.argv[1])
