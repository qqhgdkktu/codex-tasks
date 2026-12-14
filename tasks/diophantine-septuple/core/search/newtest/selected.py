"""Enumerate eligible census triples excluding triples already used in the bank and earlier primary census pass."""
import sys
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from charts import *

def census(folder):
    # Exclude every triple of each bank row, including those meeting the failed pair.
    excluded={canonical(t) for _,v,_ in rows('bank',folder) for t in itertools.combinations(v,3)}
    references=list(rows('census',folder))
    previous={canonical(tuple(v[i] for i in sorted(range(6),key=lambda j:(ratio_height(v[j]),j))[:3])) for n,v,b in references}
    used=set()
    out=[]
    stats=Counter()
    for name,v,_ in references:
        r4=[I for I in itertools.combinations(range(6),4) if reg(tuple(v[i] for i in I))]
        r5=[I for I in itertools.combinations(range(6),5) if reg(tuple(v[i] for i in I))]
        for t in itertools.combinations(range(6),3):
            stats['all']+=1
            if any(set(t)<=set(I) for I in r4):continue
            local=sum(set(t)<=set(I) for I in r5)
            if local>1:continue
            stats['eligible']+=1
            T=tuple(v[i] for i in t)
            key=canonical(T)
            if key in excluded:continue
            stats['nonbank']+=1
            if key in previous:continue
            stats['unused']+=1
            h=max(map(ratio_height,T))
            if h<100:continue
            stats['large']+=1
            z=tuple(v[i] for i in range(6) if i not in t)
            out.append((len(r5),local,h,name,''.join(str(i+1) for i in t),T,z))
    good=[]
    for row in sorted(out):
        key=canonical(row[-2])
        if key in used:continue
        used.add(key)
        good.append(row)
    stats['distinct']=len(good)
    return good,stats

if __name__=='__main__':
    data,counts=census(Path(sys.argv[1]))
    print(counts)
    print(Counter((a,b) for a,b,*_ in data))
    for k in (200,500,1000,2000,5000,10000):print(k,Counter((a,b) for a,b,*_ in data if _[0]<=k))
