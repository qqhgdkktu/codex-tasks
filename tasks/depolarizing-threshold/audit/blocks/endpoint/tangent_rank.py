from state import *
def verify_tangent():
    q,z,*w=root()
    # Deterministic test matrices may be indefinite. The tangent at W_3 tensor I
    # is tested against symmetric products L^tensor4, restricted to S.
    F0,_=coeffs(0)
    Y0=kron(J.ravel(),I[0],I[0],I[0])
    Y1=kron((np.diag([1,-1])@J).ravel(),I[0],I[0],I[0])
    u=np.array([v*z**j for v in w for j in range(4)],object)
    T=np.zeros((11,40),object)
    for k in range(10):
        for j in range(4):
            T[k,4*k+j]=z**j
            if j:T[-1,4*k+j]=w[k]*j*z**(j-1)
    rng=np.random.default_rng(7701);rows=[]
    X=F0.reshape(40,-1)
    # Exact products by fixed-size integers with explicit overflow bounds.
    for _ in range(24):
        r=rng.integers(-2,3,len(rawB))
        L=np.einsum('i,ijk->jk',r+r[tr],rawB)
        g=math.gcd(*map(int,L.ravel()));L//=g
        assert np.array_equal(L,L.T)
        m=int(abs(L).max())
        assert (32*m)**3*int(abs(X).max())**2*32**3<2**62
        V=F0
        for a in range(1,4):V=np.moveaxis(np.moveaxis(V,a,-1)@L,-1,a)
        H=X@V.reshape(40,-1).T
        a,b=int(Y0@L@Y0),int(Y0@L@Y1)
        p=T@(H.astype(object)@u)
        rows.append([a*t for t in p[:10]]+[b*t for t in p[:10]]+[a*p[-1]])
    M=Mat(rows)
    G=M.transpose()*M
    assert G.det()>0
    print('independent stationary tangent directions PASS 21',flush=True)
if __name__=='__main__':verify_tangent()
