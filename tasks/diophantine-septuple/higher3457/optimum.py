"""Find a small subcollection with no local product-of-norm obstruction."""
from localnorm import *
from itertools import combinations
def run():
    bits={};fields=[(l,M) for l in [0,1] for M in range(32,64)]
    rows=[]
    for p in [0]+small:
        D,V,G,R,T,hs=analyze(p)
        target=[a^b^c for a,b,c in zip(G[4],G[5],G[6])]
        for x in range(1,len(T)):
            if any(hs(x,y) for y in target):
                cov=sum(1<<j for j,t in enumerate(fields) if x not in V[t])
                assert cov
                bits[p,x]=cov
    print("local tests",len(bits),len(set(bits.values())),flush=True)
    red=[z for z in set(bits.values()) if not any(w!=z and w&z==w for w in set(bits.values()))]
    print("irredundant",len(red),flush=True)
    cands=[sum(1<<j for j,z in enumerate(red) if z>>i&1) for i in range(len(fields))]
    allbits=(1<<len(red))-1
    cache={0:[]}
    def solve(rem):
        if rem in cache:return cache[rem]
        z=min((z for j,z in enumerate(red) if rem>>j&1),key=int.bit_count)
        best=None
        for i,s in enumerate(cands):
            if z>>i&1:
                val=[i]+solve(rem & ~s)
                if best is None or len(val)<len(best):best=val
        cache[rem]=best
        return best
    sol=solve(allbits)
    chosen=[fields[i] for i in sol]
    assert all(any(z>>i&1 for i in sol) for z in bits.values())
    print(len(chosen),chosen,"states",len(cache))
    json.dump(dict(fields=fields,chosen=chosen,rows=[[int(p),x,cov] for (p,x),cov in bits.items()]),open('optimum.json','w'))
if __name__=="__main__":run()
