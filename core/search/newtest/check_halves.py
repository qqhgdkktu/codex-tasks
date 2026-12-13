"""Verify the recovery controls by doubling each target rather than extracting halves."""
from audit import *
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from verify import combine

def main(folder):
    bank,census,excluded,old,known=inputs(folder)
    recovered=set()
    for name,v in bank.items():
        bad,=failures(v)
        for indices in combinations([i for i in range(7) if i not in bad],3):
            T=tuple(v[i] for i in indices)
            a,b,c=T
            d=(a*b,b*c,c*a)
            k=a*b*c
            S=(Q(1),rt(prod(1+u for u in d)))
            P=(Q(0),k)
            def point(z):return k*z,k*rt(prod(1+t*z for t in T))
            def x(U):return U[0] if U else None
            def neg(U):return (U[0],-U[1])
            for i in bad:
                V=[P]+[point(z) for j,z in enumerate(v) if j not in indices and j!=i]
                seen={None,Q(1)}
                for A,B in combinations(V,2):
                    for Y in (B,neg(B)):
                        W=combine(A,Y,d)
                        seen.update(x(combine(W,Z,d)) for Z in (None,S,neg(S)))
                R=point(v[i])
                if x(combine(R,R,d)) in seen:
                    recovered.add((name,''.join(str(i+1) for i in indices),i+1))
    assert {('AS037','124',3),('AS077','346',7)}<=recovered
    print('recoverable by the tested half-words',len(recovered),'of 1840')
    with open('all-search.csv') as f:
        labels=[(r['id'],r['indices']) for r in csv.DictReader(f) if r['seed_r5']=='0']
    H=Counter()
    hits=audit_hits(census,known,'half')
    with open('half-search.csv') as f:
        data=csv.DictReader(f)
        for name,ids in labels:
            row=next(data)
            assert name==row.pop('id') and ids==row.pop('indices')
            R={k:int(v) for k,v in row.items()}
            assert R['triangles']==1+hits.pop((name,ids,'triangles'),0)
            n=R['vertices']
            assert n>=3 and 3<=R['edges']<=n*(n-1)//2 and R['four']==0
            H.update(R)
            H.update(graphs=1,pairs=n*(n-1)//2,with_extra=int(R['extra']>0))
        assert next(data,None) is None
    print('all strict cases',dict(H))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    main(Path(sys.argv[1]))
