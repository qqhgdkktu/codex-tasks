from local import *
from scipy import sparse as sp, linalg as la
import time,os
def tiny(a):return np.where(abs(a)>1e-10,a,0.)
def splitperm(k,m):
    """Project onto one copy from each S_m representation, within m equal-spin sites."""
    dim=k**m
    idx=np.arange(dim).reshape((k,)*m)
    def proj(seq,sign=False):
        X=np.zeros((dim,dim))
        for p in it.permutations(seq):
            mul=(-1)**sum(a>b for h,a in enumerate(p) for b in p[h+1:]) if sign else 1
            q=np.arange(m);q[list(seq)]=p
            X[idx.transpose(q).ravel(),np.arange(dim)]+=mul/math.factorial(len(seq))
        return X
    A=proj(range(m));B=proj(range(m),True)
    if m==1:L=[(A,1)]
    if m==2:L=[(A,1),(B,1)]
    if m==3:L=[(A,1),(proj([0,1])-A,2),(B,1)]
    if m==4:
        R=proj([0,1])@proj([2,3])
        L=[(A,1),(proj([0,1,2])-A,3),((R+R[idx.transpose(2,3,0,1).ravel()])/2-A,2),(proj([0,1,2],True)-B,3),(B,1)]
    res=[]
    for p,d in L:
        u=projector_basis(p)
        res.append((u,d))
    return res
def projector_basis(M):
    # All columns are taken only from the range. Gram-Schmidt on small connected components.
    M=tiny(M)
    if len(M)==0:return M
    comp,lab=sp.csgraph.connected_components(sp.csr_matrix(M),directed=False)
    cols=np.flatnonzero(np.diag(M)>1e-10)
    r=0;V=np.zeros((len(M),int(round(np.trace(M)))))
    for c in set(lab[cols]):
        ix=np.flatnonzero(lab==c)
        b=M[np.ix_(ix,ix)];p=int(round(np.trace(b)))
        u=la.qr(b,mode='economic',pivoting=True)[0][:,:p]
        assert np.max(abs(u@u.T-b))<1e-9
        V[ix,r:r+p]=u;r+=p
    assert r==V.shape[1]
    return tiny(V)
splitperm=lru_cache(None)(splitperm)
def keep(js):
    return np.array([not all(scalar[j][a] for j,a in zip(js,v)) and sum(odd[j][a] for j,a in zip(js,v))%2==0 for v in it.product(*(range(sizes[j]) for j in js))])
def triangle(m):
    i,j=np.triu_indices(m)
    return i,j,np.sqrt(1.+(i!=j))
def symmap(v): # X -> v X v^t for symmetric matrices sqrt2 off-diagonals
    a,b,w=triangle(v.shape[0]);i,j,k=triangle(v.shape[1])
    v=sp.csr_matrix(v)
    def outer(P,Q):
        return sp.csr_matrix((P[:,i].multiply(Q[:,j])+P[:,j].multiply(Q[:,i])).multiply(.5*k).multiply(w[:,None]))
    return outer(v[a],v[b])
