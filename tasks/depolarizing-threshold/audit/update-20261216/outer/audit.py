"""Independent finite checks for orbit coverage and signed weights, plus negative controls."""
from itertools import combinations
from fractions import Fraction
from cover import Q,QB,GAP,positive,subdivide,aggregate
from active import signature,FLAG
from transfer import reduced,polynomial,walsh,data
from orbits import orbits
if not __debug__:raise SystemExit('enable assertions')
def neighbours(g,n):
    # No operation table. Sets of undirected edges and adjacent swaps.
    edges=list(combinations(range(n),2))
    E={z for k,z in enumerate(edges) if g&(1<<k)}
    def pack(T):
        return sum(1<<j for j,z in enumerate(edges) if z in T)
    for i in range(n):
        S=sorted(y if x==i else x for x,y in E if i in (x,y))
        yield pack(E^set(combinations(S,2)))
    for i in range(n-1):
        m=list(range(n))
        m[i],m[i+1]=m[i+1],m[i]
        yield pack({tuple(sorted((m[x],m[y]))) for x,y in E})
def orbit_check(n):
    left=set(range(1<<(n*(n-1)//2)))
    count=0
    for g,v in orbits(n):
        assert g in left
        todo=[g]
        left.remove(g)
        for h in todo:
            for t in neighbours(h,n):
                if t in left:
                    todo.append(t)
                    left.remove(t)
        assert len(todo)==v
        count+=v
    assert not left
    return count
def weights(n,g,q):
    # Sum all individual errors without a Walsh transform.
    N=1<<n
    p,d=q.numerator,3*q.denominator
    mass=[(d-3*p)**(n-w)*p**w for w in range(n+1)]
    H,E=walsh(n,g,q)
    C=[[0]*N for _ in range(N)]
    for x in range(N):
        a=0
        for k,(i,j) in enumerate(combinations(range(n),2)):
            if g&(1<<k):
                if x>>i&1:a^=1<<j
                if x>>j&1:a^=1<<i
        for z in range(N):
            j=z^a
            w=mass[(x|z).bit_count()]
            for s in range(N):
                C[s][j]+= -w if (s&x).bit_count()%2 else w
    assert all(c*E==h*d**n for v,t in zip(C,H) for c,h in zip(v,t))
    return N*N
def negative():
    # The unexcepted test must fail on the actual 3-site extremal sector at 11/50.
    assert signature(3,3,3,1)==FLAG
    for q,sign in [(Q,-1),(QB,1)]:
        H,E=walsh(3,3,q)
        block=tuple(reduced(polynomial(*p)) for p in dict(data(H,3))[1])
        (g,d),(K,k)=aggregate(block,E,False,GAP if sign>0 else 0)
        # Homogeneous K(0,9,16), i.e. (3,i)/sqrt(10).
        assert sign*sum(c*9**int(j)*16**(k-int(j)) for (i,j),c in K.to_dict().items() if not i)>0
        if sign<0:
            assert not positive(K,k) and not subdivide(K,k)
    H,E=walsh(1,0,Fraction(1,5))
    b=tuple(reduced(polynomial(*p)) for p in dict(data(H,1))[0])
    ((g,d),)=aggregate(b,E,True)
    assert g(0,0)<0 and not positive(g,d)
if __name__=='__main__':
    labels=sum(orbit_check(n) for n in range(1,7))
    pairs=sum(weights(n,g,q) for n in range(1,7) for g,_ in orbits(n) for q in (Q,QB))
    negative()
    print('Independent coverage',labels,'weights',pairs,'and negative controls PASS')
