"""Look for points R with 2R=W a short signed sum. No basis assumptions."""
from target import *

def halves(C,z):
    # W = ±S or A ± B + eps*S for distinct A,B in P and the three extensions.
    # Up to sign there are 1+6*2*3=37 words. The identity is also tested.
    pool=(C.P,)+tuple(C.point(t) for t in z)
    points={None,C.S[0]}
    for A,B in itertools.combinations(pool,2):
        for U in (B,neg(B)):
            W=C.add(A,U)
            for T in (W,C.add(W,C.S),C.add(W,neg(C.S))):
                points.add(None if T is None else T[0])
    candidates={-d/C.k for d in C.d}
    for x in points:
        if x is None:continue
        r,s,t=(root(x+d) for d in C.d)
        for u in (-s,s):
            for v in (-t,t):
                candidates.add((x+r*u+r*v+u*v)/C.k)
    result=set()
    for x in candidates:
        if x and x not in C.t and all(edge(x,a) for a in C.t):
            U=C.point(x)
            W=C.add(U,U)
            assert (None if W is None else W[0]) in points
            result.add(x)
    return result

def main(folder):
    reference,near=libraries(folder)
    checked=Counter()
    for name,ids,idx,C,pts in trials(folder):
        for h in (4,5):
            z=tuple(pts[i][0]/C.k for i in range(2,6) if i!=h)
            recovered=pts[h][0]/C.k in halves(C,z)
            checked['deletions']+=1
            checked['recovered']+=int(recovered)
            if (name,ids,idx[h-2]+1) in [('AS037','124',3),('AS077','346',7)]:
                assert recovered
                print('recovered half',name,ids,idx[h-2]+1,flush=True)
    print('control',checked,flush=True)
    data,_=census(folder)
    counts=Counter();started=time.monotonic()
    family=heads(5,3)
    with open('half-search.csv','w') as f,open('half-hits.jsonl','w') as log:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(('id','indices','extra','vertices','edges','triangles','four'))
        for nr,loc,ht,name,indices,T,z in data:
            if loc!=0:continue
            C=Curve(T)
            extra=halves(C,z)
            base=set(expand(C,(C.P,C.S)+tuple(C.point(x) for x in z),family))
            extra={x for x in extra-base if irregular(C,x)}
            V=sorted({x for x in base if irregular(C,x)}|extra)
            assert set(z)<=set(V)
            g,passed=graph(V)
            tri,four=hits(g)
            e=sum(map(len,g))//2
            n=len(V)
            counts.update(graphs=1,extra=len(extra),with_extra=int(bool(extra)),vertices=n,pairs=n*(n-1)//2,triangles=len(tri),edges=e,four=len(four))
            for I in sorted(four):
                y=tuple(V[i] for i in I)
                v=canonical(T+y)
                failed=[(i,j) for i,j in itertools.combinations(range(7),2) if not edge(v[i],v[j])]
                assert len(failed)<=1 and v not in near
                record=[name,indices,r5count(C,y),strings(v),failed]
                print('ALERT',record,flush=True)
                print(json.dumps(record),file=log,flush=True)
            for I in sorted(tri):
                X=tuple(V[i] for i in I)
                u=canonical(T+X)
                counts['outside']+=int(u not in reference)
                if set(X)!=set(z):print(json.dumps([name,indices,'other_triangle',r5count(C,X),strings(u)]),file=log)
            w.writerow((name,indices,len(extra),n,e,len(tri),len(four)))
            if counts['graphs']%1000==0:print(counts['graphs'],round(time.monotonic()-started,1),counts,flush=True)
    print('total',counts)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    main(Path(sys.argv[1]))
