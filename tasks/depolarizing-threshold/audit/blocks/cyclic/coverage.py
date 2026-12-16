"""Verify character coverage independently of the cone solver."""
from itertools import product
from pathlib import Path
from math import gcd
if not __debug__:raise SystemExit('enable assertions')
def names():
    files=sorted(p.stem for p in Path('.').glob('*.npz'))
    assert len(files)==97 and all(w.isdecimal() and len(w) in (5,6) for w in files)
    return files
def cover():
    have=set();target=set()
    for name in names():
        n,L,r,m,k,*P=map(int,name);p=P[0] if P else 0
        if m>=8:m-=10
        assert p<L and k<L
        if n==5:
            if L==5 and r==2:
                assert p==0 and m==1
                continue
            assert (L,r) in [(5,8),(3,2),(4,2)]
            for a in range(L):
                if gcd(L,a)==1:have.add((n,L,r,m,k*a%L,p*a%L))
        else:
            assert n==L==6 and r in (2,3)
            for s,l in product([-1,1],range(6)):
                i,j=(s*k+l*m)%6,(s*p+l*r)%6
                have.add((n,L,r,m,i,j))
                have.add((n,L,6-r,-m,i,j))
    for L in (3,4,5):
        for k,p in product(range(L),repeat=2):
            for m in ((1,) if L==5 else (-1,1)):
                target.add((5,L,8 if L==5 else 2,m,k,p))
    for r,a,p,k in product([2,3,4],range(7),range(6),range(6)):
        if a in (0,6) and (p+k)%6:continue
        target.add((6,6,r,a-r,k,p))
    assert not target-have,sorted(target-have)
    assert not have-target, sorted(have-target)
    print('97 data files. All',len(target),'required character sectors covered.')
    for n in (5,6):
        print('sites',n,'files',sum(t.startswith(str(n)) for t in names()),'sectors',sum(t[0]==n for t in have))
if __name__=='__main__':cover()
