"""Recompute the signed-search table independently in the standard library."""
from verify import F, sq, rt, combine, isqrt, prod, combinations, DIGEST
from itertools import product
import csv, hashlib, sys
from pathlib import Path
from math import lcm,gcd
from collections import Counter

def slopes(H):
    for n in range(1,H+1):
        for m in range(-H,H+1):
            if m and m!=n and gcd(m,n)==1:
                yield m*m,n*n,4*m*n*(n-m)*m,4*m*n*(n-m)*n

def seedset(T,sl):
    D=lcm(*(x.denominator for x in T))
    a,b,c=(int(D*x) for x in T)
    result=set()
    for u,v,r,s in sl:
        d=b*v-a*u
        if d==0:continue
        w=a*r-b*s
        q=d*d+c*w
        if q>=0 and isqrt(q)**2==q:
            z=F(D*w,d*d)
            if z and z not in T:result.add(z)
    return sorted(result)

def derive(T,Z,goal):
    a,b,c=T
    k=a*b*c
    d=(b*c,c*a,a*b)
    V=set();V0=set()
    points={z:(z*k,k*prod(rt(1+x*z) for x in T)) for z in Z}
    for l,m,n in combinations(Z,3):
        X,Y,Z1=points[l],points[m],points[n]
        clean=goal.isdisjoint([l,m,n])
        for s,t in product([-1,1],repeat=2):
            R=combine((Y[0],Y[1]*s),(Z1[0],Z1[1]*t),d)
            P=combine(X,R,d)
            if P:
                z=P[0]/k
                if z and z not in T:
                    V.add(z)
                    if clean:V0.add(z)
    return V,V0

def counts(V):
    nums=[(z.numerator,z.denominator) for z in V]
    g=[set() for _ in nums]
    edges=0
    for i,(a,b) in enumerate(nums):
        for j in range(i):
            c,d=nums[j]
            u=b*d
            y=(a*c+u)*u
            if y>=0 and isqrt(y)**2==y:
                edges+=1
                g[i].add(j)
                g[j].add(i)
    tri=set(); four=set()
    for i,adj in enumerate(g):
        for j,k in combinations(adj,2):
            if j in g[k]:tri.add(tuple(sorted((i,j,k))))
    for t in tri:
        for i,j in combinations(t,2):
            for l in (g[i]&g[j])-set(t):four.add(tuple(sorted(t+(l,))))
    return edges,len(tri),len(four)

def main(path,table):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==DIGEST
    sl=list(slopes(176))
    with table.open() as f,path.open() as source:
        rows=csv.DictReader(f)
        totals=Counter();recovered=set();clean=set();strict=[]
        for entry in csv.DictReader(source):
            name=entry['id']
            U=list(map(F,entry['entries_sorted'].split()))
            pair,=[(i,j) for i,j in combinations(range(7),2) if not sq(1+U[i]*U[j])]
            for I in combinations([i for i in range(7) if i not in pair],3):
                for i,j in combinations(I,2):
                    row=next(rows)
                    l=next(k for k in I if k not in (i,j))
                    assert name==row['id'] and row['order']==f'{i+1}{j+1}{l+1}'
                    T=U[i],U[j],U[l]
                    goal=set(U)-set(T)
                    Z=seedset(T,sl); V,V0=derive(T,Z,goal)
                    assert all(sq(1+x*z) for x in T for z in V)
                    e,t,h=counts(V)
                    m=len(Z)
                    check=dict(seeds=m,triples=4*m*(m-1)*(m-2)//6,vertices=len(V),edges=e,triangles=t,four=h,
                               target=int(goal<=V),disjoint=int(goal<=V and goal.isdisjoint(Z)),clean_representations=int(goal<=V0))
                    assert all(x==int(row[key]) for key,x in check.items()),(row,check)
                    totals.update(check)
                    if check['target']:recovered.add(name)
                    if check['disjoint']:strict.append((name,row['order']))
                    if check['clean_representations']:clean.add(name)
        assert next(rows,None) is None
        print(totals)
        print('recovered rows',len(recovered),'with representations avoiding all four targets',len(clean))
        print('recovered with disjoint seed set',strict)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    main(*map(Path,sys.argv[1:]))
