"""Independent integer slope sieve on AS086, using the three anchors only.

Run with Python 3.10+ and assertions enabled. The bound defaults to 131072.
There are no imports from the search or from external libraries.
"""
from fractions import Fraction as F
from itertools import combinations
from math import gcd,isqrt,lcm
from pathlib import Path
import sys

T=F(-2175,1888),F(-1568,1475),F(-9381,39200)
D=lcm(*(x.denominator for x in T))
A,B,C=(int(x*D) for x in T)

def quartic(m,n):
    return (B*n*n-A*m*m)**2+4*C*m*n*(n-m)*(A*m-B*n)

def square(x):
    return x>=0 and isqrt(x)**2==x

def edge(u,v):
    x=1+u*v
    return square(x.numerator) and square(x.denominator)

def masks(H):
    width=2*H+1
    all_bits=(1<<width)-1
    options=[]
    for p in range(3,180,2):
        if any(p%d==0 for d in range(2,isqrt(p)+1)):continue
        sq={r*r%p for r in range(p)}
        offsets=[0]+[int(quartic(m,1)%p in sq) for m in range(1,p)]
        rate=(sum(offsets)+1)/p
        if rate>=0.76:continue
        options.append((rate,p,sq))
    table=[]
    for rate,p,sq in sorted(options)[:24]:
        repeat=((1<<(p*((width+p-1)//p)))-1)//((1<<p)-1)
        hits=[]
        for n in range(p):
            pattern=sum(1<<j for j in range(p) if (n or (j-H)%p) and quartic(j-H,n)%p in sq)
            hits.append((repeat*pattern)&all_bits)
        table.append((p,hits))
    return table

def solve(H):
    table=masks(H)
    print('H',H,'raw pairs',(2*H+1)*H,'moduli',[p for p,t in table],flush=True)
    full=(1<<(2*H+1))-1
    survivors=primitive=roots=0
    V={}
    for n in range(1,H+1):
        cand=full
        for p,masks_p in table:
            cand&=masks_p[n%p]
            if not cand:break
        while cand:
            j=cand.bit_length()-1
            cand^=1<<j
            survivors+=1
            m=j-H
            if gcd(m,n)!=1:continue
            primitive+=1
            if not square(quartic(m,n)):continue
            roots+=1
            q=B*n*n-A*m*m
            if not q:continue
            z=F(4*D*m*n*(n-m)*(A*m-B*n),q**2)
            assert all(edge(z,x) for x in T)
            if z and z not in T:V.setdefault(z,[]).append(F(m,n))
    print('survivors',survivors,'primitive',primitive,'square slopes including degenerate',roots)
    v=sorted(V)
    with Path('explicit-slopes.tsv').open('w') as f:
        for x in v:print(x,*V[x],file=f,sep='\t')
    E={(x,y) for x,y in combinations(v,2) if edge(x,y)}
    triangles=[tr for tr in combinations(v,3) if all(e in E for e in combinations(tr,2))]
    diamonds=set(); complete=set()
    # Enumerate triangles plus a vertex touching at least two of their entries.
    for tri in triangles:
        for x in v:
            if x in tri:continue
            n=sum(edge(x,t) for t in tri)
            if n==3:complete.add(tuple(sorted(tri+(x,))))
            if n==2:diamonds.add(tuple(sorted(tri+(x,))))
    print('vertices',len(v),'edges',len(E),'triangles',len(triangles),'near',len(diamonds),'complete',len(complete))
    for obj in sorted(diamonds|complete):
        print('four',*obj)
        for x,y in combinations(obj,2):
            if not edge(x,y):print('failed radicand',1+x*y)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    solve(int(sys.argv[1]) if len(sys.argv)>1 else 131072)
