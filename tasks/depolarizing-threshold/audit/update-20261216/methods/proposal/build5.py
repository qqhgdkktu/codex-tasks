from model import *
from functools import reduce
from collections import Counter
import sys
n=5
def log(*a):print(*a,flush=True)
def tidy(M):
    M=M.tocsr();M.data=tiny(M.data);M.eliminate_zeros();return M
rows=np.array([[math.comb(k+j,j+1) for k in range(42)] for j in range(5)],np.int32)
def rank(a):
    s=0
    for j in range(5):s=s+rows[j,a[...,j]]
    return s
def all_labels():
    h=np.array(list(it.combinations_with_replacement(range(42),5)),np.int8)
    lut=np.full(len(h),-1,dtype=np.int32)
    for k in [1,2]:
        A=np.array([odd[j][v[k]] for v in labels for j in [v[0]]])
        D=np.array([scalar[j][v[k]] for v in labels for j in [v[0]]])
        h=h[(~D[h].all(axis=1))&(A[h].sum(axis=1)%2==0)]
    other=np.sort(tr[h],axis=1)
    first,second=rank(h),rank(other)
    keep=first<=second
    h=h[keep];first=first[keep];second=second[keep]
    assert len(set(first))==len(h)==175590
    lut[first]=lut[second]=np.arange(len(h))
    cnt=np.array([120//math.prod(math.factorial(k) for k in Counter(row).values()) for row in h])
    return h,np.sqrt(cnt*(1+(first!=second))),lut
@lru_cache(None)
def split(k,m):
    if m<5:return splitperm(k,m)
    shapes=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5]
    prev=[(4,),(3,1),(2,2),(2,1,1),(1,)*4]
    L=[]
    for shape,d in zip(shapes,[1,4,5,6,5,4,1]):
        p=prev.index(shape[:-1]+((shape[-1]-1,) if shape[-1]>1 else ()))
        U=sp.kron(sp.csr_matrix(splitperm(k,4)[p][0]),sp.eye(k),format='csr')
        ids=np.arange(k**5).reshape((k,)*5)
        D=sum(U[ids.swapaxes(i,4).ravel()] for i in range(4))
        J=(U.T@D).toarray()
        val=shape[-1]-len(shape)
        # spectral projection onto the content of the added box
        W=np.eye(len(J));base=prev[p]
        for i,b in enumerate(base+(0,)):
            if (i==0 or base[i-1]>b) and (b-i)!=val:W=(W@J-(b-i)*W)/(val-(b-i))
        V=tiny(U@projector_basis(W))
        L.append((V,d))
    assert sum(d*V.shape[1] for V,d in L)==k**m
    return L
def reduced(V,d,inds,weights):
    i,j,k=triangle(V.shape[1])
    v=sp.csr_matrix(V.T)
    ix=inds.ravel()
    rest=[]
    for st in range(0,len(i),384):
        sl=slice(st,st+384)
        def where(r):
            u=v[r]
            return u.indices,u.data,np.diff(u.indptr)
        a,b,c=where(i[sl]);e,f,g=where(j[sl])
        z=np.repeat(np.arange(len(c)),c*g)
        a0=np.cumsum(c)-c;e0=np.cumsum(g)-g
        o=np.arange(len(z))-np.repeat(np.cumsum(c*g)-c*g,c*g)
        left=a0[z]+o//g[z];right=e0[z]+o%g[z]
        col=inds[a[left],e[right]]
        A=sp.csr_matrix((b[left]*f[right]*k[sl][z]*math.sqrt(d)/weights[col],(z,col)),shape=(len(c),len(weights)))
        rest.append(tidy(A))
    return sp.vstack(rest)
def run():
    t0=time.time()
    tup,wt,lut=all_labels()
    log('labels',len(tup))
    cfg=[];C=[];H=[]
    for js in it.combinations_with_replacement(range(3),5):
        ids=np.flatnonzero(keep(js))
        vs=np.array(list(it.product(*(range(sizes[j]) for j in js))),np.int16)[ids]
        vals=np.empty((len(ids),len(ids),5),dtype=np.int8)
        for k,j in enumerate(js):
            vals[:,:,k]=labels.index((j,0,0))+vs[:,k,None]*sizes[j]+vs[None,:,k]
        vals.sort(axis=2)
        idx=lut[rank(vals)]
        assert idx.min()>=0
        T=reduce(lambda a,b:sp.kron(a,b,format='csr'),[sp.csr_matrix(trans(j)) for j in js])[ids][:,ids]
        opts=[split(sizes[a],js.count(a)) for a in sorted(set(js))]
        dreps=120//math.prod(math.factorial(js.count(j)) for j in set(js))
        for perm in it.product(*opts):
            if any(not p.shape[1] for p,d in perm):continue
            V=kron(*(p for p,d in perm))[ids]
            nz=np.flatnonzero(np.sum(V**2,axis=0)>1e-10)
            if not len(nz): continue
            V=V[:,nz]
            assert np.max(abs(V.T@V-np.eye(len(nz))))<1e-10
            a=sp.csr_matrix(V)
            W=projector_basis((np.eye(len(nz))+2*(a.T@T@a).toarray())/3)
            d=dreps*math.prod(p[1] for p in perm)
            C.append(reduced(V,d,idx,wt))
            H.append(symmap(W) if W.shape[1] else sp.csr_matrix((len(nz)*(len(nz)+1)//2,0)))
            cfg.append([W.shape[1],W.shape[0],d,math.prod(2*j+2 for j in js)])
        log(''.join(map(str,js)),len(cfg),np.max(cfg,axis=0)[:2],round(time.time()-t0,2))
    C=tidy(sp.vstack(C));H=tidy(sp.block_diag(H))
    rng=np.random.default_rng(77)
    for a in (C,H):
        x=rng.normal(size=a.shape[1])
        log(a.shape,a.nnz,np.linalg.norm(a.T@(a@x)-x))
        assert np.linalg.norm(a.T@(a@x)-x)<1e-8
    assert H.shape==(175590,21131)
    M=tidy(C.T@H)
    log('M',M.shape,M.nnz,round(time.time()-t0,3))
    sp.save_npz('M.npz',M);sp.save_npz('L.npz',C);sp.save_npz('H.npz',H)
    np.savez('basis.npz',tup=tup,weights=wt,lut=lut,cfg=np.array(cfg))
if __name__=='__main__':run()
