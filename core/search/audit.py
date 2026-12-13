"""Verify the finite slope-height calibration and every reported sextuple or better.
This program uses the standard library only. Run without -O.
"""
from collections import Counter
import csv
from fractions import Fraction as F
import hashlib
from itertools import combinations
import json
from math import prod, isqrt
from pathlib import Path
import sys

def sq(q):
    return q>=0 and isqrt(q.numerator)**2==q.numerator and isqrt(q.denominator)**2==q.denominator
def root(q):
    assert sq(q)
    return F(isqrt(q.numerator),isqrt(q.denominator))
def height(q):
    return max(abs(q.numerator),q.denominator)
def canonical(v):
    u=tuple(sorted(v))
    return min(u,tuple(-z for z in reversed(u)))
def fails(v):
    assert 0 not in v and len(set(v))==len(v)
    return [[i,j] for i,j in combinations(range(len(v)),2) if not sq(1+v[i]*v[j])]

def good(x,T,z):
    # R4 and R5 via the triple partition identities, independent of the symmetric-function code.
    a,b,c=T
    d=sum(T)+2*a*b*c
    p=4*(1+a*b)*(1+b*c)*(1+a*c)
    if (x-d)**2==p:return False
    return all((d-x-y+a*b*c*x*y)**2!=p*(1+x*y) for y in z if x!=y)

def best(a,b,z):
    r=root(1+a*z);s=root(1+b*z)
    ts=[(v-1)/(u-1) for u in (-r,r) for v in (-s,s)]
    for t in ts:
        assert t not in (0,1) and b!=a*t*t and z==4*t*(1-t)*(a*t-b)/(b-a*t*t)**2
    return min(ts,key=lambda t:(height(t),t))

def certificates(folder):
    bank=folder/'bank.csv'; census=folder/'census.csv'
    assert hashlib.sha256(bank.read_bytes()).hexdigest()=='042b247765b5ac8fcd700e229efe419acd5bd25630eec10cb53f4dc3c9451adc'
    assert hashlib.sha256(census.read_bytes()).hexdigest()=='d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496'
    sext=set();near=set();X=[];Y=[];T={};W={}
    with bank.open(newline='') as f,open('calibration.csv','w') as fout:
        w=csv.writer(fout,lineterminator='\n')
        w.writerow(('id','minimum','order','overlap_minimum','overlap_order','overlap_slopes_by_remaining_index'))
        for row in csv.DictReader(f):
            v=tuple(map(F,row['entries_sorted'].split()))
            assert len(v)==7
            pair,=fails(v)
            near.add(canonical(v))
            for i in pair:sext.add(canonical(v[:i]+v[i+1:]))
            name=row['id'];W[name]=v;M=[];L=[]
            for tr in combinations([i for i in range(7) if i not in pair],3):
                base=tuple(v[i] for i in tr)
                z=tuple(v[k] for k in range(7) if k not in tr)
                count=sum(good(x,base,z) for x in z)
                for i,j in combinations(tr,2):
                    k=next(k for k in tr if k not in (i,j))
                    slopes=[best(v[i],v[j],x) for x in z]
                    record=(max(map(height,slopes)),str(i+1)+str(j+1)+str(k+1),slopes)
                    M.append(record)
                    if count>=2:L.append(record)
            h,ix,t=min(M);g,iy,u=min(L)
            X.append((h,name,ix));Y.append((g,name,iy))
            w.writerow((name,h,ix,g,iy,' '.join(map(str,u))))
    with census.open(newline='') as f:
        for row in csv.DictReader(f):
            v=tuple(map(F,row['entries'].split()))
            assert len(v)==6 and not fails(v)
            sext.add(canonical(v))
            W[row['id']]=v
    print('height maxima, unrestricted and overlap',max(X),max(Y))
    print('reference sextuples and near septuples',len(sext),len(near))
    return sext,near,W

def audit(prefix,sext,near,W):
    counts=Counter();seen=set(); O=set(); R=Counter()
    with open(prefix+'-graphs.jsonl') as f:
        for row in f:
            name,indices,state,v,failed=json.loads(row)
            u=tuple(map(F,v))
            assert u==canonical(u) and len(u) in (6,7)
            assert fails(u)==failed
            if len(u)==7:expected='septuple' if not failed else 'near' if u in near else 'outside_near'
            else:expected='known_sextuple' if u in sext else 'outside_sextuple'
            assert expected==state and len(failed)<=len(u)-6
            counts[state]+=1
            if name in W:
                base=tuple(W[name][int(i)-1] for i in indices)
                assert set(base)<=set(u) or set(-x for x in base)<=set(u)
            seen.add((state,u))
            if expected=='outside_sextuple':O.add(u)
    for u in O:
        n=0
        for t in combinations(u,5):
            a,b,c,x,y=t
            n+=int((a+b+c-x-y+2*a*b*c+a*b*c*x*y)**2==4*(1+a*b)*(1+b*c)*(1+a*c)*(1+x*y))
        R[n]+=1
    print(prefix,'occurrences',dict(counts),'unique',dict(Counter(state for state,u in seen)),'outside regularity',dict(R))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    sext,near,W=certificates(Path(sys.argv[1]))
    for prefix in sys.argv[2:]:audit(prefix,sext,near,W)
