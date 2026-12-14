"""Generate bounded families of extenders and test all edges in their graphs."""
from common import *
from collections import Counter
import json,sys,time

def canonical(v):
    s=tuple(sorted(v))
    return min(s,tuple(-x for x in reversed(s)))
def strings(v):return list(map(str,v))

def words(P,h):
    if not P:yield ();return
    for i in range(-h,h+1):
        for v in words(P-1,h-abs(i)):yield (i,)+v

def heads(n,h):
    # Index 0 is P, index 1 is S, all other entries are extension points.
    return sorted((v for v in words(n,h) if (sum(v)-v[1])%2 and next(i for i in v if i)>0),
                   key=lambda v:(sum(map(abs,v)),v))

def expand(C,pts,words):
    # Cache only the suffixes needed to evaluate each integral combination.
    table={():None}
    def eva(v):
        if v not in table:
            i=len(pts)-len(v)
            q=v[0]
            if not q:R=eva(v[1:])
            else:
                s=1 if q>0 else -1
                R=C.add(pts[i] if q>0 else neg(pts[i]),eva((q-s,)+v[1:]))
            table[v]=R
        return table[v]
    out={}
    for v in words:
        R=eva(v)
        if R is None:continue
        z=R[0]/C.k
        if not z or z in C.t or z in out:continue
        assert all(edge(z,a) for a in C.t)
        out[z]=v
    return out

def masks(zs):
    # For p | denominator, allow every partner. All tests are one-sided.
    N=len(zs)
    out=[(1<<j)-1 for j in range(N)]
    for p,good in MODS:
        blocks=[0]*(p+1)
        vals=[]
        for i,z in enumerate(zs):
            d=int(z.denominator%p)
            x=int(z.numerator%p)*pow(d,-1,p)%p if d else p
            blocks[x]|=1<<i
            vals.append(x)
        keep=[blocks[p]]*p+[(1<<N)-1]
        for j,L in enumerate(good):
            if blocks[j]:
                keep[j]|=sum(blocks[k] for k in L)
        for i,x in enumerate(vals):
            out[i]&=keep[x]
    return out

def ok(p):
    sq={x*x%p for x in range(p)}
    return [[k for k in range(p) if (1+j*k)%p in sq] for j in range(p)]

MODS=[(p,ok(p)) for p in (13,17,19,23,29,31,37,41,43,47,53,59,61,67)]

def graph(zs):
    g=[set() for z in zs]
    if len(zs)<150:M=[(1<<j)-1 for j in range(len(zs))]
    else:M=masks(zs)
    passed=0
    for j,m in enumerate(M):
        while m:
            bit=m&-m; i=bit.bit_length()-1; m-=bit
            passed+=1
            if edge(zs[i],zs[j]):
                g[i].add(j);g[j].add(i)
    return g,passed

def hits(g):
    # Any triangle gives a sextuple. Two triangles sharing an edge give 20/21 or 21/21.
    tri=set(); four=set()
    for i,row in enumerate(g):
        for j in row:
            if j<i:continue
            common=row & g[j]
            for k in common:
                if j<k:tri.add((i,j,k))
            for k,l in itertools.combinations(common,2):
                four.add(tuple(sorted((i,j,k,l))))
    return tri,four

def sym(v):
    r=[Q(1)]+[Q(0)]*len(v)
    for x in v:
        for i in reversed(range(1,len(r))):r[i]+=x*r[i-1]
    return r
def reg(v):
    r=sym(v)
    return (r[1]-(r[5] if len(v)==5 else 0))**2==4*(1+r[2]+r[4])

def count_good(C,v):
    # Number of irregular quartets T+x having no regular quintuple T+x+y in the candidate.
    return sum(not reg(C.t+(x,)) and all(not reg(C.t+(x,y)) for y in v if x!=y) for x in v)

def scan(C,V,H,name,ids,log,known,near):
    V=list(V)
    g,passed=graph(V)
    tri,four=hits(g)
    n=len(V); e=sum(map(len,g))//2
    H.update(dict(graphs=1,vertices=n,pairs=n*(n-1)//2,exact_pairs=passed,edges=e,
                  triangles=len(tri),nonpositive_vertices=sum(x<0 for x in V),
                  zero_radicand_edges=sum(1 for i,row in enumerate(g) for j in row if i<j and V[i]*V[j]==-1),
                  zero_radicand_spokes=sum(1 for x in V for a in C.t if x*a==-1)))
    for k,W in [(3,tri),(4,four)]:
        for I in sorted(W):
            v=tuple(V[i] for i in I)
            target=canonical(C.t+v)
            fails=[(i,j) for i,j in itertools.combinations(range(k+3),2) if not edge(target[i],target[j])]
            assert len(fails)<=k-3
            if k==4:
                status='septuple' if not fails else 'near' if target in near else 'outside_near'
                if count_good(C,v)>=2:H['overlap_'+status]+=1
            else:
                status='known_sextuple' if target in known else 'outside_sextuple'
            H[status]+=1
            log.write(json.dumps([name,ids,status,strings(target),fails])+'\n')
            if status in ('septuple','outside_near'):print('ALERT',name,ids,status,strings(target),flush=True)

def libraries(folder):
    near=set(); known=set()
    for n,v,bad in rows('bank',folder):
        near.add(canonical(v))
        for i in bad: known.add(canonical(v[:i]+v[i+1:]))
    for n,v,bad in rows('census',folder):known.add(canonical(v))
    return known,near

def main(folder=DATA,bound=6,limit=None):
    known,near=libraries(folder)
    H=Counter(); start=time.monotonic()
    family=heads(6,bound)
    print('bank all four, height in coefficient l1',bound,'words',len(family),'comparison sets',len(known),len(near),flush=True)
    with open('bank-graphs.jsonl','w') as log:
        for j,(name,ids,idx,C,pts) in enumerate(trials(folder)):
            if limit is not None and j>=limit:break
            V=expand(C,pts,family)
            assert all(P[0]/C.k in V for P in pts[2:])
            scan(C,V,H,name,ids,log,known,near)
            if j%100==99:print(j+1,round(time.monotonic()-start,2),H,flush=True)
    print('total',H,flush=True)

if __name__=='__main__':main(*([Path(sys.argv[1])]+list(map(int,sys.argv[2:])) if len(sys.argv)>1 else []))
