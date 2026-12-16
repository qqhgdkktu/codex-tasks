"""Cover eight vertices by extending the seven-vertex traversal.
All edges used to merge extensions are explicit local complementations or swaps.
No completeness theorem about a catalogue of graph orbits is required.
"""
from orbits import *
def lift(g,t):
    a=rows(7,g)
    return encode([v|(((t>>i)&1)<<7) for i,v in enumerate(a)]+[t])
def restrict(h):
    a=rows(8,h)
    return encode([z&127 for z in a[:7]]),a[7]
def seven():
    step=tables(7)
    size=1<<21
    op=bytearray(size)
    for g in range(size):
        if op[g]:continue
        op[g]=255
        queue=[g]
        for x in queue:
            for k,y in enumerate(step(x)):
                if not op[y]:queue.append(y);op[y]=1+k
        assert list(step(g))==[lc(7,g,i) for i in range(7)]+[swap(7,g,i) for i in range(1,7)]
        yield 7,g,len(queue)
    assert all(op)
    roots=[g for g,v in enumerate(op) if v==255]
    def normal(h):
        x,_=restrict(h)
        while op[x]!=255:
            k=op[x]-1
            h=lc(8,h,k) if k<7 else swap(8,h,k-6)
            x,_=restrict(h)
        return h
    gs={lift(g,t) for g in roots for t in range(128)}
    assert len(gs)==len(roots)*128
    parent={g:g for g in gs}
    def root(g):
        while parent[g]!=g:
            parent[g]=parent[parent[g]]
            g=parent[g]
        return g
    for g in sorted(gs):
        for i in range(8):
            for h in (lc(8,g,i),swap(8,g,i)):
                v,w=sorted((root(g),root(normal(h))))
                parent[w]=v
    clusters={}
    for h in gs:
        g=root(h)
        clusters[g]=clusters.get(g,0)+1
    assert sum(clusters.values())==128*len(roots)
    for g,z in sorted(clusters.items()):
        yield 8,g,z
if __name__=='__main__':
    a=list(seven())
    for n in (7,8):
        s=[(g,k) for i,g,k in a if i==n]
        print(n,len(s),sum(k for g,k in s),s,flush=True)
