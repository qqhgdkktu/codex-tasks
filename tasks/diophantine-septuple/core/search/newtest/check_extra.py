"""Standard-library verification of all additional independent point certificates."""
import sys
from pathlib import Path
sys.dont_write_bytecode=True
from audit import *
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from verify import reduction,mod3rank

def main(folder):
    bank,census,excluded,old,known=inputs(folder)
    with open('all-search.csv') as f:
        labels=[(r['id'],r['indices']) for r in csv.DictReader(f) if r['all_r5']=='0']
    checks=Counter();ranks=Counter()
    with open('extra.jsonl') as f:
        rows=iter(map(json.loads,f))
        for name,ids in labels:
            n,t,p0,pr,extra,nv,ne,nt,nf,transverse=next(rows)
            assert name==n and ids==t and 3<=nv and 3<=ne<=nv*(nv-1)//2 and nt>=1 and nf==0
            v=census[name]
            T=tuple(v[int(i)-1] for i in ids)
            z=tuple(x for x in v if x not in T)
            assert score(T,z)==(0,0) and all(not regular(q) for q in combinations(v,5))
            a,b,c=T
            k=a*b*c
            d=(a*b,b*c,c*a)
            V=[(Q(0),k),(Q(1),rt(prod(1+u for u in d)))]
            V+=[(k*x,k*rt(prod(1+x*t for t in T))) for x in z]
            V+=[tuple(map(Q,item)) for item in extra]
            assert all(y*y==prod(x+t for t in d) for x,y in V)
            if p0 is not None:
                reduction(d,V,p0,True)
                M=[reduction(d,V,p) for p in pr]
                assert mod3rank(M)==len(V)
                ranks[len(V)]+=1
            else:
                assert not extra and not pr
            if not extra:assert not transverse
            checks.update(graphs=1,vertices=nv,pairs=nv*(nv-1)//2,edges=ne,triangles=nt,four=nf,transverse=transverse)
        assert next(rows,None) is None
    other=audit_hits(census,known,'extra')
    assert sum(x for (name,indices,k),x in other.items() if k=='triangles')==checks['triangles']-checks['graphs']
    print('independent columns certified',dict(sorted(ranks.items())))
    print('extension totals',dict(checks))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    main(Path(sys.argv[1]))
