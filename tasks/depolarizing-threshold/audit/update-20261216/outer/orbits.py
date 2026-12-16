"""Exhaustive labeled graphs, modulo local complementation and vertex permutations."""
from itertools import combinations
if not __debug__:raise SystemExit('enable assertions')
def rows(n,G):
    a=[0]*n
    for k,(i,j) in enumerate(combinations(range(n),2)):
        if G>>k&1:a[i]|=1<<j;a[j]|=1<<i
    return a
def encode(a):
    return sum(((a[i]>>j)&1)<<k for k,(i,j) in enumerate(combinations(range(len(a)),2)))
def lc(n,G,i):
    a=rows(n,G)
    for k in range(n):
        if (a[i]>>k)&1:a[k]^=a[i]^(1<<k)
    return encode(a)
def swap(n,G,i):
    p=list(range(n));p[0],p[i]=p[i],p[0]
    a=rows(n,G)
    return encode([sum(((a[p[k]]>>p[j])&1)<<j for j in range(n)) for k in range(n)])
def tables(n):
    from array import array
    m=n*(n-1)//2
    z=m//2
    # LC toggles between neighbors of its center. Toggle masks from
    # the disjoint halves must include pairs crossing the halves.
    masks=array('I',(encode([(v^(1<<i)) if v>>i&1 else 0 for i in range(n)]) for v in range(1<<n)))
    lo=[rows(n,k) for k in range(1<<z)]
    hi=[rows(n,k<<z) for k in range(1<<(m-z))]
    trans=[([swap(n,k,i) for k in range(1<<z)],[swap(n,k<<z,i) for k in range(1<<(m-z))]) for i in range(1,n)]
    def step(g):
        u,v=g&((1<<z)-1),g>>z
        for a,b in zip(lo[u],hi[v]):yield g^masks[a|b]
        for a,b in trans:yield a[u]|b[v]
    return step
def orbits(n):
    m=n*(n-1)//2
    assert 1<=n<=7
    step=tables(n)
    seen=bytearray(1<<m)
    for g in range(len(seen)):
        if seen[g]:continue
        assert list(step(g))==[lc(n,g,i) for i in range(n)]+[swap(n,g,i) for i in range(1,n)]
        seen[g]=1;queue=[g]
        for x in queue:
            for y in step(x):
                if not seen[y]:queue.append(y);seen[y]=1
        yield g,len(queue)
    assert all(seen)
if __name__=='__main__':
    for n in range(1,8):
        s=list(orbits(n))
        print(n,len(s),sum(x[1] for x in s),s,flush=True)
