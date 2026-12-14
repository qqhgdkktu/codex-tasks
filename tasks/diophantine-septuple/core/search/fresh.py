"""Generate triples without using the bank, using two low-height anchors."""
from charts import *
def small(B):
    return [Q(i,j) for i in range(-B,B+1) if i for j in range(1,B+1) if math.gcd(i,j)==1]

def fresh(B,F):
    anchor=small(B)
    origins=small(F)
    for a,b in itertools.combinations(sorted(anchor),2):
        if a+b>0 or not edge(a,b): continue
        seen=set()
        for t in origins:
            r=b-a*t*t
            if not r:continue
            c=4*t*(1-t)*(a*t-b)/(r*r)
            if not c or c in seen or ratio_height(c)<100: continue
            assert c not in (a,b) and edge(a,c) and edge(b,c)
            seen.add(c)
            yield (a,b,c)

def batch(folder,B,F,H,extend):
    reference,near=libraries(folder)
    origin=set(canonical(t) for v in reference for t in itertools.combinations(v,3))
    pari=Pari()
    pari.default("nbthreads", 1)  # Keep the independent PARI enumeration single-threaded.
    Hst=Counter();seen=set();start=time.monotonic()
    family={i:heads(2+i,3) for i in range(extend+1)}
    print('PARI',pari.version(),'anchors',B,'slope',F,'chart',H,'seeds',extend,flush=True)
    with open('fresh-graphs.jsonl','w') as log,open('fresh-sizes.csv','w') as size:
        w=csv.writer(size,lineterminator='\n');w.writerow(('id','a','b','c','raw','expanded','edges','triangles','four'))
        for T in fresh(B,F):
            key=canonical(T)
            if key in seen:continue
            seen.add(key)
            j=len(seen)
            C=Curve(T)
            V=quartic(pari,T,H)
            original=len(V)
            seeds=tuple(sorted(V,key=lambda x:(ratio_height(x),x))[:extend])
            Hst.update(dict(raw=original,zero_triples=int(any(x==-1 for x in C.d)),in_comparison=int(key in origin)))
            pts=(C.P,C.S)+tuple(C.point(z) for z in seeds)
            V.update(expand(C,pts,family[len(seeds)]))
            before=Hst.copy()
            scan(C,V,Hst,'F'+str(j),'123',log,reference,near)
            change=Hst-before
            w.writerow([j,*strings(T),original,len(V),change['edges'],change['triangles'],sum(change[k] for k in ('near','outside_near','septuple'))])
            if j%2000==0:print(j,round(time.monotonic()-start,2),Hst,flush=True)
    print('total',Hst,flush=True)

if __name__=='__main__':batch(Path(sys.argv[1]),*map(int,sys.argv[2:]))
