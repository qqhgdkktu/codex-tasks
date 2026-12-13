"""Exact second stage of the antipodal search; Python standard library only."""
from data import Q,canonical,edges,fixture,require
from itertools import combinations
from math import gcd,isqrt
from pathlib import Path
import sys,json

def good(D,z):
    n=D*(z.numerator**2+z.denominator**2)
    return z>0 and isqrt(n)**2==n

def slopes(D,H):
    out=set()
    for r in range(isqrt(D//2)+1):
        s=isqrt(D-r*r)
        if s*s+r*r!=D:continue
        L=isqrt(2*H*H//D)
        for u in range(1,isqrt(L)+1):
            for v in range(isqrt(L-u*u)+1):
                m,n=abs(s*(u*u-v*v)-2*r*u*v),abs(r*(u*u-v*v)+2*s*u*v)
                if 1<=m<=H and 1<=n<=H and gcd(m,n)==1:
                    out.update((Q(m,n),Q(n,m)))
    return out

def inputs(path):
    z=None
    for line in Path(path).read_text().splitlines():
        p,*ns=line.split()
        if p=='B':
            if z is not None:yield z
            D,m,n,size=map(int,ns)
            z=D,Q(m,n),size,set()
        elif p=='h':
            x=Q(*map(int,ns))
            require(x!=z[1] and good(z[0],x) and good(z[0],z[1]**2/x),'first pass')
            z[3].add(x)
        else:raise ValueError(line)
    if z is not None:yield z

def pairlist(D,B,hs):
    require(good(D,B),'B')
    orient={u for h in hs for u in (h/B,B/h)}
    for r,s in combinations(sorted(orient),2):
        if len({1,r,s,r*s})==4 and good(D,B*r*s):yield r,s

def extend(D,B,r,s,H):
    a=B*r*s
    require(all(good(D,x) for x in (a,B,B*r,B*s,B/r,B/s)),'initial square classes')
    h=slopes(D,H)
    ds=set()
    for u in (Q(1),r,s,r*s):
        for v in h:
            d=v/u
            if all(good(D,d*w) for w in (Q(1),r,s,r*s) if w!=u):ds.add(d)
    pairs=[]
    for d in sorted(ds):
        t=B/d
        def x(z):return a*(z*z-1)/(a*a+z*z)
        row=(a,-1/a,x(r),x(s),x(r*s),x(t),x(a*d))
        require(not edges(row),'unpaid edge')
        pairs.append({'d':str(d),'valid':(0 not in row and len(set(row))==7),'entries':list(map(str,row))})
    return pairs

def run(path,H):
    nt=nm=np=nl=0
    cases=[]
    seen=set()
    for D,B,N,hs in inputs(path):
        seen.add(D)
        nt+=1
        nm+=len(hs)
        np+=N
        for r,s in pairlist(D,B,hs):
            nl+=1
            cases.append({'D':D,'B':str(B),'r':str(r),'s':str(s),'a':str(B*r*s)})
    for c in cases:
        c['answers']=extend(c['D'],Q(c['B']),Q(c['r']),Q(c['s']),H)
        for answer in c['answers']:
            if answer['valid']:print('SEPTUPLE',answer,flush=True)
    return {'classes':len(seen),'centres':nt,'trials':np,'hits':nm,'pairs':nl,'families':cases}

def control():
    for D in (1,2,5,10,13,17,65,85,130,281):
        H=70
        direct={Q(i,j) for i in range(1,H+1) for j in range(1,H+1) if good(D,Q(i,j))}
        require(slopes(D,H)==direct,('exhaustive',D))
    D,B=281,Q(16,5)
    vec=slopes(D,500000)
    require(len(vec)==21232,'orientation count')
    hs={w for w in vec if w!=B and good(D,B*B/w)}
    require(len(hs)==7,'partner count')
    found=list(pairlist(D,B,hs))
    require(found==[(Q(150625,945574),Q(493,350))],'coupling')
    res=extend(D,B,*found[0],500000)
    for row in res:
        vals=list(map(Q,row['entries']))
        vals.remove(Q(0))
        require(canonical(vals)==canonical(fixture('antipodal-six')),'known sextuple')
    require(len(res)==2 and not any(q['valid'] for q in res),'control endpoints')

if __name__=='__main__':
    control()
    result=run(sys.argv[1],int(sys.argv[2]))
    out=json.dumps(result,indent=2,sort_keys=True)
    Path(sys.argv[3]).write_text(out+'\n')
    print({k:v for k,v in result.items() if k!='families'})
