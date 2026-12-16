"""Dyadic lower bound. Dot products have integral operands, absolute sum
strictly below 2^53. Binary64 with ordinary matrix products is exact here."""
from maps import *
from product import mm
def compress(D,projs):
    tup,_,counts=tables()
    assert sum(len(layout(js)[0])**2 for js in types4)<250000
    Q=np.asarray([math.isqrt(b*b//int(r)) for r in counts.tolist()],float)
    T=np.asarray([math.isqrt((b//2)**2*int(r)) for r in counts.tolist()],float)
    assert max(counts)<=48 and min(counts)>=1
    boundrows(D.T,2*b*b)
    Y=np.rint(D.toarray()*Q[:,None]/b)
    Z0=np.zeros_like(Y);covered=np.zeros(len(Y),int)
    for js in types4:
        ids=layout(js)[0];n=len(ids)
        rows,r=np.unique(ids,return_index=True)
        covered[rows]+=1
        i,j=np.divmod(r,n)
        F0=projs[js]
        W=np.rint(F0*b)
        assert np.max(abs(F0*b-W))<=.5 and n<=305
        boundrows(W,2*b*b);boundrows(W.T,2*b*b)
        local=Y[rows,:]
        use=np.flatnonzero(local.any(axis=0))
        for t in range(0,len(use),max(16,3_000_000//(n*n))):
            cols=use[t:t+max(16,3_000_000//(n*n))]
            A=Y[ids[:,:,None],cols].transpose(2,0,1).copy()
            for h in range(2):
                U=A.reshape(-1,n)
                assert np.max(np.einsum('ij,ij->i',U,U))<=2*b*b
                # (Y W^t)^t W^t gives W Y W^t because Y is symmetric
                A=np.rint(mm(U,W.T)/b).reshape(-1,n,n).transpose(0,2,1).copy()
            Z0[rows[:,None],cols]=A[:,i,j].T
    assert np.all(covered==1)
    assert np.max(np.abs(Z0))<=2*b
    Z0=np.rint(Z0*T[:,None]/(b//2))
    boundrows(Z0.T,2*b*b)
    return Z0
def verify_gap(P,gens=None):
    if gens is None:gens=images()
    start=time.time()
    U=np.load(base/'fill.npy',allow_pickle=False)
    assert U.dtype==np.float64 and U.shape==(2552,21)
    boundrows(U,2*b*b)
    H=mm(U,U.T).astype(np.int64)
    for i,(F0,D) in enumerate(zip(P,gens,strict=True)):
        M=compress(D,F0)
        print('compress',i,round(time.time()-start,2),flush=True)
        G=mm(M.T,M).astype(np.int64)
        assert np.max(H.diagonal()+G.diagonal())<7*b*b
        H+=G
        del M,G
    assert np.array_equal(H,H.T)
    assert np.max(abs(H))<7*b*b
    # Subtract an explicit PSD matrix then prove strict diagonal dominance.
    # No accuracy assumption on Cholesky is needed.
    approx=H/b**2
    L=np.rint(np.linalg.cholesky(approx-.021*np.eye(len(U)))*(b//4))
    boundrows(L,b*b//2-1)
    K=mm(L,L.T).astype(np.int64)
    R0=H-16*K
    assert np.max(abs(R0))<b*b//16
    for i,row in enumerate(R0.astype(np.int64)):
        assert 2*int(row[i])-sum(abs(int(t)) for t in row)>b*b//64
    print('H >= I/64 PASS',round(time.time()-start,2),'seconds',flush=True)
