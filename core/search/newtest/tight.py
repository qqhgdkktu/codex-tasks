"""Replay the best admissible chart of each known near septuple at a common bound."""
from target import *

def replay(folder,height):
    eligible={}
    with open('marked.csv') as f:
        for record in csv.DictReader(f):
            if int(record['regular_quartets'])==0 and int(record['regular_quintuples'])<=1:
                key=record['id']
                item=(int(record['best_chart_height']),record['chart_order'])
                eligible[key]=min(item,eligible.get(key,item))
    assert len(eligible)==92
    pari=Pari()
    pari.default("nbthreads", 1)  # Keep the independent PARI enumeration single-threaded.
    reference,near=libraries(folder)
    H=Counter()
    families={i:heads(2+i,3) for i in range(13)}
    with open('tight-search.csv','w') as f,open('tight-hits.jsonl','w') as out:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(('id','order','required','raw','vertices','edges','triangles','near','septuple','seeds','r5'))
        for name,v,failed in rows('bank',folder):
            required,order=eligible[name]
            T=tuple(v[int(i)-1] for i in order)
            C=Curve(T)
            goal=tuple(x for x in v if x not in T)
            assert all(irregular(C,z) for z in goal) and r5count(C,goal)<=1
            V=quartic(pari,T,height)
            assert set(goal)<=set(V) and required<=height
            seeds=tuple(sorted(V,key=lambda x:(ratio_height(x),x))[:12])
            raw=len(V)
            added=expand(C,(C.P,C.S)+tuple(C.point(x) for x in seeds),families[len(seeds)])
            V=sorted(x for x in set(V)|set(added) if irregular(C,x))
            assert set(goal)<=set(V)
            g,passed=graph(V)
            tri,four=hits(g)
            e=sum(map(len,g))//2
            n4=n5=0
            found=False
            for I in sorted(four):
                y=tuple(V[i] for i in I)
                q=canonical(T+y)
                failed=[(i,j) for i,j in itertools.combinations(range(7),2) if not edge(q[i],q[j])]
                assert len(failed)<=1
                found|=set(y)==set(goal)
                n4+=int(bool(failed));n5+=int(not failed)
                record=[name,order,r5count(C,y),strings(q),failed]
                print(json.dumps(record),file=out)
                if q not in near:print('ALERT',record,flush=True)
            assert found
            H.update(graphs=1,direct=raw,vertices=len(V),edges=e,triangles=len(tri),near=n4,septuple=n5,strict=int(r5count(C,goal)==0))
            w.writerow((name,order,required,raw,len(V),e,len(tri),n4,n5,len(seeds),r5count(C,goal)))
    print('H',height,'PARI',pari.version(),H)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    replay(Path(sys.argv[1]),int(sys.argv[2]))
