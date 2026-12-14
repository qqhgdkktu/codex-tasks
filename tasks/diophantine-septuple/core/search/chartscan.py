"""Enumerate triples in the sign-class bank or sextuple census."""
from charts import *
import argparse

def main(folder,source,H,extend,maximum,prefix):
    known,near=libraries(folder)
    pari=Pari()
    pari.default("nbthreads", 1)  # Keep the independent PARI enumeration single-threaded.
    Hst=Counter(); start=time.monotonic()
    family=heads(2+extend,3) if extend else ()
    print('PARI',pari.version(),source,'chart bound',H,'seeds',extend,'words',len(family),flush=True)
    with open(prefix+'-graphs.jsonl','w') as log,open(prefix+'-sizes.csv','w') as size:
        w=csv.writer(size,lineterminator='\n');w.writerow(('id','order','required','raw','raw_recovery','expanded','recovery','edges','triangles','four'))
        for j,(name,v,bad) in enumerate(rows('bank' if source=='overlap' else source,folder)):
            if maximum and j>=maximum:break
            if source in ('bank','overlap'):
                need,i,k,l=best_order(v,bad,source=='overlap')
            else:
                i,k,l=sorted(range(len(v)),key=lambda i:(ratio_height(v[i]),i))[:3]
                need=None
            order=i,k,l
            T=tuple(v[r] for r in order)
            C=Curve(T)
            V=quartic(pari,T,H)
            original=len(V)
            seeds=tuple(sorted(V,key=lambda x:(ratio_height(x),x))[:extend])
            leftout=set(v)-set(T)
            raw_recovery=leftout.issubset(V)
            Hst.update(dict(raw=original,raw_recovery=int(raw_recovery)))
            if source in ('bank','overlap'):assert raw_recovery==(need<=H)
            if extend:
                pts=(C.P,C.S)+tuple(C.point(z) for z in seeds)
                V.update(expand(C,pts,family if len(seeds)==extend else heads(len(pts),3)))
            recovery=leftout.issubset(V)
            Hst['recovery']+=int(recovery)
            before=Hst.copy()
            ids=''.join(str(r+1) for r in order)
            scan(C,V,Hst,name,ids,log,known,near)
            change=Hst-before
            w.writerow([name,ids,need,original,int(raw_recovery),len(V),int(recovery),change['edges'],change['triangles'],sum(change[k] for k in ('near','outside_near','septuple'))])
            if j%250==249:print(j+1,round(time.monotonic()-start,2),Hst,flush=True)
    print('total',Hst,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('folder',type=Path)
    p.add_argument('source',choices=['bank','census','overlap'])
    p.add_argument('height',type=int)
    p.add_argument('extend',type=int)
    p.add_argument('prefix')
    p.add_argument('--limit',type=int)
    a=p.parse_args()
    main(a.folder,a.source,a.height,a.extend,a.limit,a.prefix)
