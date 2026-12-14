"""Probe the 961 selected cases whose source sextuple has no regular quintuple.
Use certified extra directions, if available, and increase the coefficient bound.
"""
from target import *
from directions import points
from probe import rank,run,no3

def independent(pari,C,pts):
    base=run(C,pts,3,18)
    if len(base)!=5:return [],[],None
    p0=no3(C)
    if p0 is None:return [],[],None
    gens=points(pari,C)
    use=[]
    for G in gens:
        test=pts+tuple(use)+(G,)
        pr=run(C,test,3,18)
        if len(pr)==len(test):
            use.append(G)
            base=pr
            if len(use)==2:break
    return use,[p for p,v in base],p0

def main(folder):
    pari=Pari()
    pari.default("nbthreads", 1)  # Keep the independent PARI enumeration single-threaded.
    pari.allocatemem(48*1024*1024,256*1024*1024,silent=True)
    data,_=census(folder)
    reference,near=libraries(folder)
    H=Counter();started=time.monotonic()
    family={n:sorted((v for v in words(n,5) if (v[0]+sum(v[2:5]))%2 and next(q for q in v if q)>0),
                     key=lambda v:(sum(map(abs,v)),v)) for n in (5,6,7)}
    with open('extra.jsonl','w') as dst,open('extra-hits.jsonl','w') as log:
        for nr,loc,ht,name,indices,T,z in data:
            if nr:break
            assert loc==0
            C=Curve(T)
            pts=(C.P,C.S)+tuple(C.point(x) for x in z)
            pari.setrand(1+1000*int(name[1:])+int(indices))
            add,pr,p0=independent(pari,C,pts)
            pts+=tuple(C.add(R,R) for R in add)
            candidates=expand(C,pts,family[len(pts)])
            V=sorted(x for x in candidates if irregular(C,x))
            assert set(z)<=set(V)
            transverse=sum(any(candidates[x][5:]) for x in V)
            g,passed=graph(V)
            tri,four=hits(g)
            e=sum(map(len,g))//2
            n=len(V)
            H.update(graphs=1,vertices=n,pairs=n*(n-1)//2,triangles=len(tri),edges=e,four=len(four),transverse=transverse)
            H['directions_'+str(len(add))]+=1
            H['certified_five']+=int(p0 is not None)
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
                value=canonical(T+X)
                H['eligible']+=int(r5count(C,X)<=1)
                H['outside']+=int(value not in reference)
                if set(X)!=set(z):print(json.dumps([name,indices,'other_triangle',r5count(C,X),strings(value)]),file=log)
            print(json.dumps([name,indices,p0,pr,[strings(U)for U in add],n,e,len(tri),len(four),transverse]),file=dst)
            if H['graphs']%100==0:print(H['graphs'],round(time.monotonic()-started,2),H,flush=True)
    print('total',H)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    main(Path(sys.argv[1]))
