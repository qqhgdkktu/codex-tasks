"""Identify the only sectors delegated to the three-qubit optimum."""
from orbits import rows
from functools import lru_cache

@lru_cache(None)
def support(n,g,w):
    a=rows(n,g)
    while True:
        t=w
        for i,k in enumerate(a):
            if (w>>i)&1:t|=k
        if w==t:return w
        w=t
def signature(n,g,s,h):
    w=support(n,g,s|h)
    if w.bit_count()!=3:return None
    a=rows(n,g)
    terms=[]
    for r in range(1,1<<n):
        if r&~w or (r&s).bit_count()%2:continue
        z=sum(((v&r).bit_count()%2)<<j for j,v in enumerate(a))
        terms.append(((r|z).bit_count(),(r&h).bit_count()%2))
    assert len(terms)==3
    return tuple(sorted(terms))
FLAG=((2,0),(3,1),(3,1))
