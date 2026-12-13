"""Test extensions by regular relations of sizes 2 through 6 of every five-clique in the graph.
Pass the folder produced by pairs.py. Uses only Python's standard library,
with optional gmpy2 for speed. Writes growth.txt and closure.log via stdout.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations as choose
from math import prod,isqrt
from pathlib import Path
import sys
if '--stdlib' in sys.argv:
    from fractions import Fraction as Q
else:
    try:
        from gmpy2 import mpq as Q, isqrt
    except ImportError:
        from fractions import Fraction as Q

def root(x):
    if x<0:return None
    d=x.denominator
    n=x.numerator*d
    r=isqrt(n)
    if r*r==n:return Q(r,d)
    return None

def fives(folder):
    V=[Q(*map(int,line.split())) for line in (folder/'vertices.txt').read_text().splitlines()]
    adj=[set() for _ in V]
    with (folder/'edges.txt').open() as f:
        for line in f:
            i,j=map(int,line.split())
            adj[i].add(j)
            adj[j].add(i)
    order=sorted(range(len(V)),key=lambda i:(len(adj[i]),-i))
    rank={i:j for j,i in enumerate(order)}
    nexts=[{j for j in a if rank[i]<rank[j]} for i,a in enumerate(adj)]
    def walk(t,C):
        if len(t)==5:
            yield tuple(sorted(t))
            return
        if len(C)<5-len(t):return
        for i in C:
            yield from walk(t+(i,),C&nexts[i])
    return V,adj,walk((),set(range(len(V))))

def R(T):
    e2=sum(a*b for a,b in choose(T,2))
    e4=sum(prod(s) for s in choose(T,4))
    return (sum(T)-(prod(T) if len(T)==5 else 0))**2-4*(1+e2+e4)

def completions(T):
    rr=[root(1+a*b) for a,b in choose(T,2)]
    assert None not in rr
    p=prod(rr)
    if len(T)==2:
        return {sum(T)-2*p,sum(T)+2*p}
    if len(T)==3:
        m=sum(T)+2*prod(T)
        return {m-2*p,m+2*p}
    assert len(T)==4
    k=1-prod(T)
    h=sum(T)*(1+prod(T))+2*sum(prod(t) for t in choose(T,3))
    if k==0:
        assert h!=0
        return {R(T)/(2*h)}
    return {(h+2*p)/(k*k),(h-2*p)/(k*k)}

def coeff(t):
    a,b,c,d,e=t
    m=a*b*c
    u=m*d*e+2*m+a+b+c-d-e
    v=m*(d+e)-(a*b+a*c+b*c+2)*d*e-1
    w=4*(1+a*b)*(1+a*c)*(1+b*c)*(1+d*e)
    return (v*v-w*d*e,2*u*v-w*(d+e),u*u-w)

def roots(p):
    a,b,c=p
    if not a:
        assert b or c
        return {-c/b} if b else set()
    r=root(b*b-4*a*c)
    if r==None:return set()
    return {(-b+r)/(2*a),(-b-r)/(2*a)}

def sextic(A):
    p=coeff(A)
    for t in choose(range(5),3):
        q=tuple(A[i] for i in t)+tuple(A[i] for i in range(5) if i not in t)
        assert coeff(q)==p
    return roots(p)

def main(folder):
    V,adj,rows=fives(folder)
    idx={x:i for i,x in enumerate(V)}
    stats=Counter()
    new=defaultdict(set)
    reached=set()
    reached_full=set()
    all_six=set()
    types=Counter()
    logs=[]
    def sign_key(b,i):
        return min(tuple(sorted(b+(i,))),tuple(sorted(j^1 for j in b+(i,))))
    near_missed=set()
    examples={}
    @lru_cache(maxsize=None)
    def candidates(t):
        T=tuple(V[i] for i in t)
        out=completions(T)
        stats['distinct bases '+str(len(t))]+=1
        if len(t)==4 and prod(T)==1:
            stats['product one']+=1
            examples.setdefault('product one',(T,sorted(out)))
        if any(1+a*b==0 for a,b in choose(T,2)):
            stats['zero in '+str(len(t))]+=1
            examples.setdefault('zero in '+str(len(t)),(T,sorted(out)))
        for x in out:
            assert R(T+(x,))==0
            assert all(root(1+x*y)!=None for y in T)
        return out
    for b in rows:
        stats['signed fives']+=1
        if b>tuple(sorted(i^1 for i in b)):continue
        stats['canonical fives']+=1
        old=set.intersection(*(adj[i] for i in b))
        A=tuple(V[i] for i in b)
        generated=set()
        for k in (3,4):
            for t in choose(b,k):
                tail=[V[i] for i in b if i not in t]
                for x in candidates(t):
                    if x==0 or x in A:continue
                    stats['routes from '+str(k)]+=1
                    if any(root(1+x*y)==None for y in tail):continue
                    stats['extensions from '+str(k)]+=1
                    generated.add(x)
                    if x not in idx:
                        new[x].add(A)
                    else:
                        assert idx[x] in old
                        reached.add(min(tuple(sorted(b+(idx[x],))),tuple(sorted(i^1 for i in b+(idx[x],)))))
        tags=defaultdict(set)
        for x in generated:tags[x].add('45')
        for k in (1,2):
            for t in choose(b,k):
                T=tuple(V[i] for i in t)
                for x in ({-1/T[0]} if k==1 else completions(T)):
                    if x==0 or x in A:continue
                    stats['routes from '+str(k)]+=1
                    if any(root(1+x*y)==None for y in A):continue
                    stats['extensions from '+str(k)]+=1
                    tags[x].add(str(k+1))
        X=sextic(A)
        stats['Gibbs candidate count '+str(len(X))]+=1
        for x in X:
            if x==0 or x in A:continue
            if any(root(1+x*y)==None for y in A): continue
            stats['Gibbs valid']+=1
            if x not in idx:
                new[x].add(A)
            if x not in generated:stats['Gibbs extra']+=1
            tags[x].add('6')
        generated=set(tags)
        for i in old:
            all_six.add(sign_key(b,i))
            types[','.join(sorted(tags.get(V[i],set()))) or '-']+=1
        for x in generated:
            if x not in idx:new[x].add(A)
            else:
                assert idx[x] in old
                reached_full.add(sign_key(b,idx[x]))
        logs.append((b,sorted(old),[(idx[x],','.join(sorted(v))) for x,v in sorted(tags.items()) if x in idx]))
        seen=generated|{V[i] for i in old}
        stats['paired extensions available']+=len(seen)*(len(seen)-1)//2
        for x,y in choose(sorted(seen),2):
            if root(1+x*y)!=None:
                print('SEVEN',*A,x,y)
                stats['successes']+=1
            elif not ({x,y} & generated):
                near_missed.add(A)
        stats['fives with some generated extension']+=bool(generated)
        stats['fives with two generated extensions']+=len(generated)>=2
    print(dict(sorted(stats.items())))
    print('sextuples reached up to sign',len(reached),'unreached failing bases',len(near_missed))
    print('new signed values from canonical bases',len(new),'distinct magnitudes',len({abs(x) for x in new}))
    for k,(t,z) in examples.items():print(k,*t,'->',*z)
    print('all rules together',len(reached_full),'of',len(all_six),'sextuples reached up to sign')
    print('types per (base,extension):',sorted(types.items()))
    for t in sorted(all_six-reached_full):
        print('unreached',*(V[i] for i in t))
    with open('bases.txt','w') as f:
        for b,old,tag in sorted(logs):
            print(*b,'|',*old,'|',*(str(i)+':'+s for i,s in tag),file=f)
    with open('growth.txt','w') as f:
        for x,bases in sorted(new.items()):
            for row in sorted(bases):print(x,*row,file=f)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled.')
    main(Path(sys.argv[1]))
