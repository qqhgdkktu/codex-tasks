from common import *
from probe import rank,run,no3
from collections import Counter
import json

def shortwords(q,h):
    if q==0:
        yield ()
        return
    for v in range(-h,h+1):
        for w in shortwords(q-1,h-abs(v)):
            yield (v,)+w

def getrel(C,pts,h=3):
    table={}
    rs=set()
    for v in shortwords(6,h):
        P=None
        for x,m in zip(pts,v):
            if m:P=C.add(P,C.mul(m,x))
        for w in table.setdefault(P,[]):
            r=tuple(a-b for a,b in zip(v,w))
            if next(a for a in r if a)<0:r=tuple(-a for a in r)
            rs.add(r)
        table[P].append(v)
    return sorted(rs,key=lambda r:(sum(abs(i) for i in r),r))

def obtain(C,pts,h=3):
    ps=run(C,pts)
    if len(ps)==6:return ps,[],[]
    rel=getrel(C,pts,h)
    basis=[]
    for r in rel:
        if rank(basis+[r],101)>len(basis):basis.append(r)
    return ps,rel,basis

def compute(folder):
    hist=Counter();recover=Counter(); byrow={}; logs=[]
    for name,ids,idx,C,pts in trials(folder):
        ps,rs,bs=obtain(C,pts)
        n=len(ps)
        if n+len(bs)<6:ps,rs,bs=obtain(C,pts,4)
        assert n+len(bs)==6 and rank(bs,2)==len(bs)
        witness=no3(C)
        assert witness is not None
        hist[n]+=1
        for h in (4,5):
            best=next((r for r in rs if abs(r[h])==1),None)
            if best: state='recover'
            elif n+len(bs)==6 and all(not r[h] for r in bs):state='independent'
            else:
                assert all(r[h]%2==0 for r in bs)
                best=next(r for r in rs if abs(r[h])==2)
                state='halve'
            recover[state]+=1
            byrow.setdefault(name,Counter())[state]+=1
            logs.append(dict(name=name,triple=ids,omitted=idx[h-2]+1,rank=n,p0=witness,state=state,ps=[p for p,v in ps],basis=bs,rel=best))
    print(hist,recover)
    print('byrow',Counter((c['recover'],c['independent'],c['halve']) for c in byrow.values()))
    print('AS086',byrow['AS086'])
    print('halve',[(g['name'],g['triple'],g['omitted'],g['basis']) for g in logs if g['state']=='halve'][:20])
    with open('relations.jsonl','w') as f:
        for record in logs:f.write(json.dumps(record)+'\n')

if __name__=='__main__':
    import sys
    compute(Path(sys.argv[1]) if len(sys.argv)>1 else DATA)
