"""Sorted rays of the one-excitation subspace. Only an integer test accepts a matrix."""
from w_basis import pieces,weights5,lo,cut5,other5
from pathlib import Path
from functools import lru_cache
from itertools import combinations
import numpy as np,ctypes as ct,time,math,sys
Q=2**50
def prepare(q,m):
    path=Path(__file__).resolve().with_name('gram.so')
    lib=ct.CDLL(str(path))
    ptr=np.ctypeslib.ndpointer(np.int64,flags='C_CONTIGUOUS')
    lib.checkbounds.argtypes=[ptr,ct.c_int];lib.gram.argtypes=[ptr]*3+[ct.c_int]
    ids,parts,s=pieces(q,m);n=len(ids)
    assert parts.shape==(15,n,n) and np.array_equal(parts,parts.transpose(0,2,1))
    C=np.ascontiguousarray((parts*Q//(s*s)).transpose(1,2,0),dtype=np.int64)
    assert lib.checkbounds(C,n)==1
    flat=np.asarray(parts,dtype=float).reshape(15,-1)/(s*s)
    def gram(w,L):
        A=np.ascontiguousarray(w,dtype=np.int64)
        B=np.ascontiguousarray(np.rint(L*Q),dtype=np.int64)
        assert A.shape==(15,) and B.shape==(n,n)
        return bool(lib.gram(C,A,B,n))
    assert not gram([0]*15,np.eye(n))
    return flat,gram,n
def midpoint(x,y):
    z=[a*sum(y)+b*sum(x) for a,b in zip(x,y)]
    h=math.gcd(*z)
    return tuple(i//h for i in z)
def distance(x,y):
    return sum((a/sum(x)-b/sum(y))**2 for a,b in zip(x,y))
def cover(m,q=lo):
    st=time.time()
    flat,gram,n=prepare(q,m)
    good=bad=leaves=maximum=rejected=0
    @lru_cache(None)
    def pair(x,y):
        nonlocal good,bad,rejected
        assert min(x+y)>=0 and min(sum(x),sum(y))>0
        den=2*sum(x)*sum(y)
        w=weights5(x,y)
        assert min(w)>=0 and sum(w)<=den
        H=(np.array([a/den for a in w])@flat).reshape(n,n)
        for exp in [29,32]:
            try:L=np.linalg.cholesky(H-np.eye(n)*2.**(-exp))
            except np.linalg.LinAlgError:
                if exp==29:continue
                bad+=1
                return False
            if gram([Q*a//den for a in w],L):
                good+=1
                return True
            rejected+=1
        return False
    work=[(tuple(tuple(int(i<=j) for i in range(5)) for j in range(5)),0)]
    if m==1:work=[(tuple(cut5(10)[:i+1]+other5[i:]),0) for i in range(4)]
    print('q',q,'sector',m,'roots',len(work),'matrix order',n,flush=True)
    while work:
        simplex,depth=work.pop()
        assert depth<64 and len(simplex)==5
        maximum=max(maximum,depth)
        for x in simplex:
            if not pair(x,x):raise ValueError((x,'vertex'))
        split=None;length=-1
        for i,j in combinations(range(5),2):
            x,y=sorted((simplex[i],simplex[j]))
            if not pair(x,y) and distance(x,y)>length:
                split=i,j
                length=distance(x,y)
        if split is None:
            leaves+=1
            if leaves%2000==0:print(leaves,good,bad,maximum,round(time.time()-st,2),flush=True)
        else:
            i,j=split
            z=midpoint(simplex[i],simplex[j])
            for e in split:
                a=list(simplex);a[e]=z
                work.append((tuple(a),depth+1))
    print('PASS',m,'leaves',leaves,'depth',maximum,'integer pd',good,'failed choleskys',bad,'failed gram',rejected,'seconds',round(time.time()-st,3))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('No -O')
    for m in list(map(int,sys.argv[1:])) or range(-5,6):cover(m)
