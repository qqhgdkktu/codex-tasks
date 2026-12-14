"""Small coefficient search with certified directions transverse to the visible span."""
from graphs import *

def augmented(folder,bound):
    directions={(g['name'],g['triple']):g for g in map(json.loads,open('directions.jsonl'))}
    known,near=libraries(folder)
    H=Counter(); start=time.monotonic()
    family={}
    with open('augmented-graphs.jsonl','w') as log:
        for name,ids,idx,C,pts in trials(folder):
            if (name,ids) not in directions:continue
            extra=[tuple(map(Q,r)) for r in directions[name,ids]['extra']]
            for x,y in extra:assert y*y==math.prod(x+d for d in C.d)
            pts+=tuple(C.add(P,P) for P in extra)
            n=len(pts)
            if n not in family:
                family[n]=sorted((v for v in words(n,bound) if (v[0]+sum(v[2:6]))%2 and next(i for i in v if i)>0),
                                  key=lambda v:(sum(map(abs,v)),v))
                print('coordinates',n,'bound',bound,'words',len(family[n]),flush=True)
            V=expand(C,pts,family[n])
            H['transverse']+=sum(any(r[6:]) for r in V.values())
            assert all(p[0]/C.k in V for p in pts[2:6])
            scan(C,V,H,name,ids,log,known,near)
            if H['graphs']%50==0:print(H['graphs'],round(time.monotonic()-start,2),H,flush=True)
    print('total',H,flush=True)

if __name__=='__main__':augmented(Path(sys.argv[1]),int(sys.argv[2]))
