"""Variable-base search. Every graph is complete for the stated root domain."""
from fractions import Fraction as Q
from itertools import combinations
from math import gcd,isqrt
from pathlib import Path
import json,sys
from data import canonical,edges,fixture,require,root,local

PRIMES = (13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97)

def projective(points,u,v,p):
    sq={t*t%p for t in range(p)}
    inv=[p]+[pow(i,-1,p) for i in range(1,p)]
    bits={t:bytearray((len(points)+7)//8) for t in sq|{p}}
    ix=bytearray()
    for i,(m,n,_) in enumerate(points):
        b=inv[n%p]
        t=p if b==p else (m*b)**2%p
        bits[t][i//8] |= 1<<(i%8)
        ix.append(t)
    masks={x:int.from_bytes(a,'little') for x,a in bits.items()}
    def edge(s,t):
        if s==p:return t==p or (t-1)%p in sq
        if t==p:return (s-1)%p in sq
        return (u*u+v*v*(s-1)*(t-1))%p in sq
    allow=[0]*(p+1)
    for s in masks:allow[s]=sum(mask for t,mask in masks.items() if edge(s,t))
    return ix,allow

def graph(b,H,smooth=0,brute=False):
    u,v=b.numerator,b.denominator
    require(b and H>=2,'base or height')
    if smooth:
        ok=[False]+[True]+[False]*(2*H-1)
        for t in range(2,len(ok)):
            ok[t]=any(t%j==0 and ok[t//j] for j in range(2,smooth+1))
    seq=[(m,n,m*m-n*n) for n in range(1,H+1) for m in range(1,H+1)
         if m!=n and gcd(m,n)==1 and (m*m-n*n)*v*v!=u*u*n*n
         and (not smooth or (ok[n] and ok[abs(m-n)] and ok[m+n]))]
    primes=[p for p in PRIMES if u*v*(u*u+v*v)%p]
    tests=[projective(seq,u,v,p) for p in primes]
    N=len(seq)
    adj=[set() for _ in seq]
    work=0
    for i,(_,n,w) in enumerate(seq):
        mask=(1<<i)-1
        for ix,allow in tests:
            mask &= allow[ix[i]]
            if not mask:break
        j=-1
        # Strip the highest bit. All remaining candidate indices are smaller.
        while mask:
            j=mask.bit_length()-1
            mask^=1<<j
            _,l,z=seq[j]
            n2=(u*n*l)**2+v*v*w*z
            work+=1
            if n2>=0 and isqrt(n2)**2==n2:
                adj[i].add(j)
                adj[j].add(i)
    def x(i):
        _,n,w=seq[i]
        return Q(v*w,u*n*n)
    if brute:
        xs=list(map(x,range(N)))
        require(len(set(xs)|{b,Q(0)})==N+2,'distinct')
        for i,j in combinations(range(N),2):
            require((j in adj[i])==(root(1+xs[i]*xs[j]) is not None),('different graph',i,j))
    # Enumerate K4 once by increasing indices. Use ALL common neighbours.
    n4=0
    n5=set()
    n6=set()
    near=set()
    for i,a in enumerate(adj):
        for j in a:
            if j<=i:continue
            v2=a&adj[j]
            for k in v2:
                if k<=j:continue
                v3=v2&adj[k]
                for l in v3:
                    if l<=k:continue
                    n4+=1
                    block=(i,j,k,l)
                    all4=v3&adj[l]
                    for s in all4:n5.add(tuple(sorted(block+(s,))))
                    for s,t in combinations(all4,2):
                        item=tuple(sorted(block+(s,t)))
                        (n6 if s in adj[t] else near).add(item)
    row={'b':str(b),'H':H,'smooth':smooth,'vertices':N,'edges':sum(map(len,adj))//2,
         'tested':work,'K4':n4,'K5':len(n5),'K6':len(n6),'almost':len(near)}
    for label,bank,bad in [('six',n5,0),('seven',n6,0),('near',near,1)]:
        row[label]=[]
        for group in sorted(bank):
            tup=tuple(sorted([b]+list(map(x,group))))
            require(len(set(tup))==len(tup) and 0 not in tup and len(edges(tup))==bad,label)
            row[label].append([str(t) for t in tup])
    return row

def controls():
    out=[]
    for b,h,expected in [('75/7',39,(946,379,6,1,0)),('95/112',449,(123026,150730,82,2,0)),('512/315',149,None)]:
        r=graph(Q(b),h,brute=h==39)
        if expected:require(tuple(r[k] for k in ('vertices','edges','K4','K5','K6'))==expected,r)
        if h==39:
            require(set(r['six'][0])==set('53/84 75/7 273/100 1953/100 224/867 32/525'.split()),'sextuple')
        if h==449:
            require([str(t) for t in sorted(fixture('gibbs'))] in r['near'],'Gibbs')
            require(1+Q(196,45)*Q(38269,6480)==Q(1948081,72900),'Gibbs obstruction')
        print(r,flush=True)
        out.append(r)
    return out

if __name__=='__main__':
    if len(sys.argv)==2:out=controls()
    else:
        H=int(sys.argv[2])
        out=[]
        for b in map(Q,sys.argv[3:]):
            r=graph(b,H)
            print({k:v for k,v in r.items() if k not in ('six','seven','near')},flush=True)
            out.append(r)
    Path(sys.argv[1]).write_text(json.dumps(out,indent=2)+'\n')
