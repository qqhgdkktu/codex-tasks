"""Audit R4 and R5 on all 920 marked triples of the 92-row bank.
Standard library only. Run python3 calibration.py /path/to/bank.csv.
"""
import csv
from collections import Counter
from fractions import Fraction as Q
import hashlib
from itertools import combinations
from math import isqrt, prod
from pathlib import Path
import sys

DIGEST='042b247765b5ac8fcd700e229efe419acd5bd25630eec10cb53f4dc3c9451adc'

def sq(q):
    return q>=0 and isqrt(q.numerator)**2==q.numerator and isqrt(q.denominator)**2==q.denominator

def rt(q):
    assert sq(q)
    return Q(isqrt(q.numerator),isqrt(q.denominator))

def regular(v):
    assert len(v) in (4,5)
    e2=sum(x*y for x,y in combinations(v,2))
    e4=sum(prod(w) for w in combinations(v,4))
    e5=prod(v) if len(v)==5 else 0
    return (sum(v)-e5)**2==4*(1+e2+e4)

def score(T,z):
    a,b,c=T
    d=a+b+c+2*a*b*c
    p=4*(1+a*b)*(1+b*c)*(1+a*c)
    k=a*b*c
    r4=[(d-x)**2==p for x in z]
    r5=[(d-x-y+k*x*y)**2==p*(1+x*y) for x,y in combinations(z,2)]
    assert r4==[regular(T+(x,)) for x in z]
    assert r5==[regular(T+(x,y)) for x,y in combinations(z,2)]
    return sum(r4),sum(r5)

def height(x):
    return max(abs(x.numerator),x.denominator)

def best(a,b,z):
    r,s=rt(1+a*z),rt(1+b*z)
    ts=[(v-1)/(u-1) for u in (-r,r) for v in (-s,s)]
    assert all(4*t*(1-t)*(a*t-b)==z*(b-a*t*t)**2 and b!=a*t*t for t in ts)
    return min(map(height,ts))

def main(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==DIGEST
    allscores=Counter()
    limits=[[],[]]
    dist=[Counter(),Counter()]
    gaps=[[],[]]
    ids=set()
    with path.open(newline='') as stream,open('marked.csv','w') as dst,open('rows.csv','w') as sums:
        marked=csv.writer(dst,lineterminator='\n')
        rows=csv.writer(sums,lineterminator='\n')
        marked.writerow(('id','triple','regular_quartets','regular_quintuples','best_chart_height','chart_order'))
        rows.writerow(('id','admissible','strict','admissible_min','strict_min'))
        for row in csv.DictReader(stream):
            name=row['id']
            assert name not in ids
            ids.add(name)
            v=tuple(map(Q,row['entries_sorted'].split()))
            assert len(v)==len(set(v))==7 and 0 not in v
            failed,=[(i,j) for i,j in combinations(range(7),2) if not sq(1+v[i]*v[j])]
            assert row['failing_pair_1based']==f'({failed[0]+1},{failed[1]+1})'
            fits=[[],[]]
            for I in combinations([i for i in range(7) if i not in failed],3):
                T=tuple(v[i] for i in I)
                z=tuple(v[k] for k in range(7) if k not in I)
                m,n=score(T,z)
                allscores[m,n]+=1
                H,order=min((max(best(v[i],v[j],x) for x in z),
                             str(i+1)+str(j+1)+str(sum(I)-i-j+1)) for i,j in combinations(I,2))
                marked.writerow((name,''.join(str(i+1) for i in I),m,n,H,order))
                if m==0 and n<=1:fits[0].append((H,order))
                if m==0 and n==0:fits[1].append((H,order))
            minima=[]
            for j in (0,1):
                dist[j][len(fits[j])]+=1
                if fits[j]:
                    H,order=min(fits[j])
                    limits[j].append((H,name,order))
                    minima.append(H)
                else:
                    gaps[j].append(name)
                    minima.append('')
            rows.writerow((name,len(fits[0]),len(fits[1]),*minima))
    assert len(ids)==92 and sum(allscores.values())==920
    print('histogram (r4,r5):',dict(sorted(allscores.items())))
    for j in (0,1):
        print(['admissible','strict'][j],'marked triples',sum(k*n for k,n in dist[j].items()),'rows',len(limits[j]),'row histogram',dict(sorted(dist[j].items())))
        print('missing',gaps[j])
        print('largest minimum among qualifying rows',max(limits[j]))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    main(Path(sys.argv[1]))
