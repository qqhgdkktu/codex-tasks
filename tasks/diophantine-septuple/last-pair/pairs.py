"""Recombine signed values without preserving any of the original tuples.

Usage: python3 pairs.py DIR_WITH_PINNED_CSVS [--inverse] [--height H]
Output in the current directory. No third-party Python modules.
"""
import argparse
import csv
import hashlib
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter, defaultdict
from math import gcd, isqrt
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'general'))
import data

PRIMES = (31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,
          103,107,109,113,127,131,137,139,149,151,157,163,167,173)

def compatible(x,y):
    d=x.denominator*y.denominator
    w=(d+x.numerator*y.numerator)*d
    return w>=0 and isqrt(w)**2==w

def universe(seeds,inverse=False,height=0):
    v={abs(x) for t in seeds for x in t}
    if inverse:v.update({1/x for x in v})
    if height:
        v.update(Q(a,b) for a in range(1,height+1) for b in range(1,height+1) if gcd(a,b)==1)
    return [t for x in sorted(v) for t in (x,-x)]

def table(V,p):
    # A zero denominator modulo p imposes no restriction in this sieve.
    n=len(V)
    group=[bytearray((n+7)//8) for _ in range(p+1)]
    residues=bytearray(n)
    for i,x in enumerate(V):
        b=x.denominator%p
        r=(x.numerator*pow(b,-1,p))%p if b else p
        group[r][i//8]|=1<<(i%8)
        residues[i]=r
    group=[int.from_bytes(g,'little') for g in group]
    sq={t*t%p for t in range(p)}
    masks=[]
    for r in range(p):
        bits=group[p]
        for s in range(p):
            if (1+r*s)%p in sq:bits|=group[s]
        masks.append(bits)
    masks.append((1<<n)-1)
    return residues,masks

def graph(V):
    n=len(V)
    tabs=[table(V,p) for p in PRIMES]
    adj=[set() for _ in V]
    survivors=0
    for i,x in enumerate(V):
        bits=(1<<i)-1
        for residues,masks in tabs:
            bits &= masks[residues[i]]
        survivors+=bits.bit_count()
        while bits:
            j=bits.bit_length()-1
            bits ^= 1<<j
            if compatible(x,V[j]):
                adj[i].add(j)
                adj[j].add(i)
    return adj,survivors

def cliques(adj):
    # Orient by degree, breaking ties by index. Each clique has one first vertex.
    count=Counter()
    sext=set()
    sept=set()
    order=sorted(range(len(adj)),key=lambda i:(len(adj[i]),i))
    rank={i:j for j,i in enumerate(order)}
    out=[{j for j in a if rank[i]<rank[j]} for i,a in enumerate(adj)]
    def walk(t,remain):
        k=len(t)+1
        count[k]+=len(remain)
        for i in remain:
            u=t+(i,)
            if k==6:sext.add(tuple(sorted(u)))
            if k==7:sept.add(tuple(sorted(u)))
            elif k<7 and out[i]:
                new=remain & out[i]
                if new:walk(u,new)
    walk((),set(order))
    return count,sext,sept

def write_tuples(path,rows):
    with open(path,'w') as f:
        for t in sorted(rows):
            print(*t,file=f)

def analyse(V,adj,seeds,bank):
    count,six,seven=cliques(adj)
    print('cliques by size (both signs)',sorted(count.items()),flush=True)
    sixQ=set()
    for t in six:
        w=tuple(V[i] for i in t)
        assert not data.edges(w)
        sixQ.add(data.canonical(w))
    assert set(seeds)<=sixQ
    five=defaultdict(set)
    for t in six:
        for i in t:
            five[tuple(j for j in t if i!=j)].add(i)
    near=set()
    tested=0
    successful=Counter()
    failed={}
    for b,ext in five.items():
        for i,j in combinations(sorted(ext),2):
            tested+=1
            u=tuple(sorted(b+(i,j)))
            q=tuple(V[k] for k in u)
            if compatible(V[i],V[j]):
                assert u in seven
                successful[u]+=1
            else:
                assert j not in adj[i]
                assert len(data.edges(q))==1
                near.add(data.canonical(q))
                failed[u]=(i,j)
    assert set(successful)==seven and all(n==21 for n in successful.values())
    assert len(failed)+21*len(seven)==tested
    known={data.canonical(b+(x,y)) for _,b,x,y in bank}
    assert known<=near
    print('five-subsets of sextuples by number of extensions',sorted(Counter(map(len,five.values())).items()))
    print('last pairs tested',tested,'failed',len(failed),'passed',21*len(seven))
    print('up to global sign: sextuples',len(sixQ),'outside seeds',len(sixQ-set(seeds)),
          'almost septuples',len(near),'outside bank',len(near-known),'septuples',len(seven)//2)
    write_tuples('extra-six.txt',sixQ-set(seeds))
    write_tuples('extra-near.txt',near-known)
    write_tuples('seven.txt',{data.canonical(tuple(V[i] for i in t)) for t in seven})
    with open('last.csv','w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(('base','x','y','radicand','square'))
        for b in sorted(five):
            for i,j in combinations(sorted(five[b]),2):
                out.writerow((' '.join(str(V[k]) for k in b),V[i],V[j],1+V[i]*V[j],int(j in adj[i])))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('--inverse',action='store_true')
    parser.add_argument('--height',type=int,default=0)
    args=parser.parse_args()
    seeds,bank=data.load(args.folder)
    V=universe(seeds,args.inverse,args.height)
    print('seed sextuples',len(seeds),'bank',len(bank),'signed vertices',len(V),
          'pairs',len(V)*(len(V)-1)//2,flush=True)
    with open('vertices.txt','w') as f:
        for x in V:print(x.numerator,x.denominator,file=f)
    adj,survivors=graph(V)
    print('after modular screening',survivors,'edges',sum(map(len,adj))//2,flush=True)
    with open('edges.txt','w') as f:
        for i,w in enumerate(adj):
            for j in sorted(w):
                if j<i:print(i,j,file=f)
    print('SHA256',*(hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in ('vertices.txt','edges.txt')),flush=True)
    analyse(V,adj,seeds,bank)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled.')
    main()
