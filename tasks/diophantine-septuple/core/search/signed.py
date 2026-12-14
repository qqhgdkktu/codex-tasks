"""Use the AS086 search rule on all three marked charts per bank triple."""
from charts import *

def signed(folder,H):
    known,near=libraries(folder)
    pari=Pari()
    pari.default("nbthreads", 1)  # Keep the independent PARI enumeration single-threaded.
    counts=Counter()
    threshold=time.monotonic()
    with open('signed-graphs.jsonl','w') as log,open('signed-sizes.csv','w') as details:
        w=csv.writer(details,lineterminator='\n')
        w.writerow(('id','order','seeds','triples','vertices','edges','triangles','four','target','disjoint','clean_representations'))
        for name,ids,idx,C,pts in trials(folder):
            target={p[0]/C.k for p in pts[2:]}
            for i,j in itertools.combinations(range(3),2):
                k=3-i-j
                notation=ids[i]+ids[j]+ids[k]
                T=C.t[i],C.t[j],C.t[k]
                seeds=sorted(quartic(pari,T,H))
                P=[C.point(x) for x in seeds]
                V=set()
                independent=set()
                for u,v,wk in itertools.combinations(range(len(P)),3):
                    clean=not any(seeds[a] in target for a in (u,v,wk))
                    for s in (P[v],neg(P[v])):
                        Z=C.add(P[u],s)
                        for t in (P[wk],neg(P[wk])):
                            X=C.add(Z,t)
                            if X is None:continue
                            x=X[0]/C.k
                            if not x or x in T:continue
                            V.add(x)
                            if clean:independent.add(x)
                assert all(edge(x,y) for x in V for y in T)
                before=counts.copy()
                scan(C,sorted(V),counts,name,notation,log,known,near)
                diff=counts-before
                N=math.comb(len(P),3)*4
                R=[int(target.issubset(V)),int(target.issubset(V) and target.isdisjoint(seeds)),int(target.issubset(independent))]
                counts.update(words=N,seed_count=len(P),target=R[0],disjoint=R[1],clean=R[2])
                w.writerow((name,notation,len(P),N,len(V),diff['edges'],diff['triangles'],sum(diff[k] for k in ('near','outside_near','septuple')),*R))
                if counts['graphs']%300==0:print(counts['graphs'],round(time.monotonic()-threshold,2),counts,flush=True)
    print('total',counts)

if __name__=='__main__':signed(Path(sys.argv[1]),int(sys.argv[2]))
