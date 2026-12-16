"""Dyadic matrices for the singular value bound. Coordinates are normalized
orbit sums. Entries are integers in units 2^-25."""
from valid import *
import scipy.sparse as sp
b=2**25
def integral(a):
    assert np.isfinite(a).all() and (abs(a)<=2**53).all() and np.array_equal(a,np.rint(a))
def rounding_maps(tag):
    cols,lut,counts=tables()
    weight=(np.prod((N*ds).astype(object)[cols],axis=1)*counts).tolist()
    # a local change of units, then its fourth power
    if tag=='S':
        ss=syms();d=math.lcm(*(r for _,r in ss))
        den=9*d**4
        parts=[(np.eye(42,dtype=int),d**4)]+[(G,c*(d//r)**4) for (G,r),c in zip(ss,[2,2,4])]
    else:
        G,d=relation({'A':(2,3,4),'B':(2,)}[tag])
        den=d**4;parts=[(G,1)]
    ops=[]
    for G,c in parts:
        assert 48*int(abs(G).max())**4*int(c)<2**63
        ops.append(([(np.flatnonzero(u),np.asarray(u[np.flatnonzero(u)],np.int64)) for u in G],int(c)))
    rows=[];cl=[];data=[];diag=0;total=0
    for i,r in enumerate(cols.tolist()):
        tmp={}
        for op,c in ops:
            p=np.array([0],np.int64);v=np.array([c],np.int64)
            for u in r:
                jj,l=op[u]
                p=(42*p[:,None]+jj).ravel()
                v=(v[:,None]*l).ravel()
            ids=lut[p]
            for j,t in zip(ids.tolist(),v.tolist()):
                if j>=0:tmp[j]=tmp.get(j,0)+t
        diag+=tmp.get(i,0)
        for j,t in tmp.items():
            if t:
                w=math.isqrt((t*t*weight[i]*b*b)//(den*den*weight[j]))
                assert w<=b
                total+=1
                if w:
                    rows.append(i);cl.append(j);data.append(w if t>0 else -w)
    if tag=='S':assert diag==den*2552
    assert total<4_000_000
    print(tag,'nonzeros before rounding',total,'trace',F(diag,den) if tag=='S' else '-',flush=True)
    r=len(cols)
    Z0=sp.csr_matrix((np.array(data,dtype=float),(rows,cl)),shape=(r,r))
    return Z0
def boundrows(A,n):
    # integer sums of squares; nonnegative sums above the cut cannot pass
    if sp.issparse(A):
        integral(A.data)
        assert np.max(A.multiply(A).sum(axis=1))<=n
    else:
        integral(A)
        assert np.max(np.einsum('ij,ij->i',A,A))<=n
def mul(A,B):
    boundrows(A,2*b*b);boundrows(B.T,2*b*b)
    C=(A.astype(np.int64)@B.astype(np.int64)).astype(np.float64)
    if sp.issparse(C):
        C=C.tocsr();C.sum_duplicates()
        C.data=np.rint(C.data/b)
        C.eliminate_zeros()
        print('entries',C.nnz,flush=True)
    else:C=np.rint(C/b)
    return C
def seed():
    M=sp.load_npz(base/'seed.npz')
    M.sum_duplicates();M.sort_indices();M.check_format(full_check=True)
    assert M.shape==(19493,2552) and M.dtype==np.float64 and M.has_canonical_format
    boundrows(M.T,2*b*b)
    assert sum(int(x)**2 for x in M.data)<51**2*b*b
    return M
def images():
    M=seed()
    S=rounding_maps('S')
    p=mul(S,M)
    a=mul(rounding_maps('A'),p)
    G=rounding_maps('B')
    yield p;yield a;yield mul(G,p);yield mul(G,a)
