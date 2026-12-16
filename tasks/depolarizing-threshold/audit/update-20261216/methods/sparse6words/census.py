"""Generate and cross-check all support orbits on the five-cube."""
from itertools import permutations,combinations
from collections import Counter
import math
from classes import C
def images(c):
    coords={tuple(sorted(sum(k for j,k in enumerate(bits) if w>>j&1) for w in c)) for bits in permutations((1,2,4,8,16))}
    return {tuple(sorted(w^mask for w in shifted)) for shifted in coords for mask in range(32)}
def fixed(c):
    return any(len({s&bit for s in c})==1 for bit in (1,2,4,8,16))
masks=[m for m in range(32)if m.bit_count()==2]
def all_pairs(c):
    return all(len(set(x&m for x in c))==4 for m in masks)
def pair_reduce(c):
    return any(all((x^b) in c for x in c)for b in (1,2,4,8,16))
def best(c,m):
    for n in range(4,0,-1):
        for a in combinations(c,n):
            if len(set(x&m for x in a))==n and len(set(x&(31^m)for x in a))==n:
                return n
def hist(c):return sorted(best(c,m)for m in masks)
def census(certified=()):
    if not __debug__:raise SystemExit('Enable assertions')
    certified=set(certified)
    assert len(C)==422 and certified<=set(range(len(C)))
    assert not any(all_pairs(c)for c in combinations(range(32),5))
    # Codes of six-element supports, computed independently from the orbit generator.
    sets=set(sum(1<<j for j in c) for c in combinations(range(32),6))
    assert len(sets)==math.comb(32,6)==906192
    counts=Counter(); orbits=Counter()
    byrank=Counter(); needed={}; pairwise=[]
    full_ct=0;allpairs_ct=0; exceptions=[]
    for i,c in enumerate(C):
        orbit=images(c)
        assert not fixed(c) and all(len(set(s))==6 for s in orbit)
        for s in orbit:sets.remove(sum(1<<j for j in s))
        h=hist(c); tot=sum(h);byrank[tot]+=len(orbit)
        if all_pairs(c):
            pairwise.append(i);allpairs_ct+=len(orbit)
        if tot>=38:needed[i]=h
        if pair_reduce(c):kind='local rotation'
        elif i in certified:kind='integer'
        else:
            kind='open';exceptions.append((i,tot,h.count(4)))
        counts[kind]+=len(orbit);orbits[kind]+=1
    assert len(sets)==78960 and all(fixed([j for j in range(32) if s>>j&1])for s in sets)
    counts['fixed']=len(sets)
    assert sum(counts.values())==906192
    print('all pairs',pairwise,allpairs_ct)
    print('matching sum >=39',[i for i,h in needed.items()if sum(h)>=39],byrank[39]+byrank[40])
    print('matching sum >=38',list(needed),byrank[38]+byrank[39]+byrank[40])
    print('counts',dict(counts),'orbits (without fixed)',dict(orbits))
    print('total covered by supplied verifications',906192-counts['open'])
    print('unverified at sum >=38',[(i,t,k) for i,t,k in exceptions if t>=38])
    assert [i for i,h in needed.items()if sum(h)>=39]==[334,361,417,418,419,420,421]
    assert [i for i,h in needed.items()if sum(h)==40]==[417,420,421]
    assert byrank[40]==1104 and byrank[39]==9600 and byrank[38]==45280
    return exceptions
if __name__=='__main__':census()
