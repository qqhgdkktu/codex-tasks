"""Finite extension graphs over census triples satisfying the required quartet conditions."""
from selected import *

def irregular(C,z):
    a,b,c=C.t
    return (a+b+c+2*a*b*c-z)**2!=4*(1+a*b)*(1+b*c)*(1+a*c)

def r5count(C,z):
    a,b,c=C.t
    d=a+b+c+2*a*b*c
    p=4*(1+a*b)*(1+b*c)*(1+a*c)
    return sum((d-u-v+a*b*c*u*v)**2==p*(1+u*v) for u,v in itertools.combinations(z,2))

def search(folder,height,limit,prefix):
    pari=Pari()
    pari.default("nbthreads", 1)  # Keep the independent PARI enumeration single-threaded.
    family={i:heads(5+i,3) for i in range(3)}
    cases,stats=census(folder)
    reference,near=libraries(folder)
    print('selection',stats,'H',height,'limit',limit,'PARI',pari.version(),flush=True)
    records=Counter()
    start=time.monotonic()
    with open(prefix+'-search.csv','w') as f,open(prefix+'-hits.jsonl','w') as hits_out:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(('id','indices','all_r5','seed_r5','chart_new','vertices','pairs','edges','triangles','eligible','strict','outside','near','septuple','zero_spokes','zero_edges'))
        for index,(nr,loc,ht,name,indices,T,z) in enumerate(cases[:limit],1):
            C=Curve(T)
            assert all(irregular(C,u) for u in z) and r5count(C,z)==loc
            raw=set()
            for i,j in itertools.combinations(range(3),2):
                k=3-i-j
                raw.update(quartic(pari,(T[i],T[j],T[k]),height))
            raw.difference_update(z)
            extra=tuple(sorted(raw,key=lambda x:(ratio_height(x),x))[:2])
            pts=(C.P,C.S)+tuple(C.point(x) for x in z+extra)
            V=expand(C,pts,family[len(extra)])
            V=sorted(x for x in set(V)|raw if irregular(C,x))
            assert set(z)<=set(V)
            g,passed=graph(V)
            tri,four=hits(g)
            n=len(V)
            e=sum(map(len,g))//2
            n4=n5=outside=miss=sol=0
            for I in sorted(tri):
                X=tuple(V[i] for i in I)
                regular=r5count(C,X)
                n4+=int(regular<=1)
                n5+=int(regular==0)
                v=canonical(T+X)
                if v not in reference:
                    outside+=1
                if set(X)!=set(z):
                    print(json.dumps([name,indices,'other_triangle',regular,strings(v)]),file=hits_out)
            for I in sorted(four):
                X=tuple(V[i] for i in I)
                v=canonical(T+X)
                failed=[(i,j) for i,j in itertools.combinations(range(7),2) if not edge(v[i],v[j])]
                assert len(failed)<=1 and v not in near
                regular=r5count(C,X)
                miss+=int(bool(failed));sol+=int(not failed)
                record=[name,indices,'near' if failed else 'septuple',regular,strings(v),failed]
                print('ALERT',record,flush=True)
                print(json.dumps(record),file=hits_out,flush=True)
            assert n4>=1
            nzs=sum(u*v==-1 for u in T for v in V)
            nze=sum(V[i]*V[j]==-1 for i,G in enumerate(g) for j in G if j>i)
            w.writerow((name,indices,nr,loc,len(raw),n,n*(n-1)//2,e,len(tri),n4,n5,outside,miss,sol,nzs,nze))
            records.update(dict(graphs=1,direct=len(raw),vertices=n,pairs=n*(n-1)//2,edges=e,triangles=len(tri),
                                eligible=n4,strict=n5,outside=outside,near=miss,septuple=sol,zero_spokes=nzs,zero_edges=nze))
            if index%1000==0:
                print(index,round(time.monotonic()-start,1),records,flush=True)
                f.flush()
    print('total',records,flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    search(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
