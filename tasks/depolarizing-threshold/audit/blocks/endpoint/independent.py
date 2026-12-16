"""Cross-checks outside the argument about the singular value.
The first compares exact integer polynomials in the noise parameter.
The complex-vector and permutation tests are regression checks only.
"""
from valid import *
def local_paulis():
    # 1, X, -i Y, Z act by real signed permutations.
    P=[I,E[1]+E[2],J,E[0]-E[3]]
    units=[np.outer(a,b) for a,b in it.product(I,repeat=2)]
    U=kron(I,J,I,I,I).astype(object)
    for n,r in [(0,1),(3,16),(3,8),(9,16)]:
        def phi(L):
            return 3*(r-n)*L+n*sum(A@L@A.T for A in P[1:])
        def block(i,j):
            A=units[i];B=units[j]
            return [(3*r)*phi(A.T@B),(3*r)*phi(B@A.T),phi(A).T@phi(B)]
        H=np.array([[block(i,j) for j in range(4)] for i in range(4)]).transpose(2,0,3,1,4).reshape(3,8,8)
        m,d=localK(F(n,r))
        for x,y in zip(m,H):
            M=(x@rawB.reshape(42,-1).astype(object)).reshape(32,32)
            assert np.array_equal(U.T@M@U*(3*r)**2,d*np.kron(y,np.eye(4,dtype=int)).astype(object))
    print('Pauli and elementary matrices PASS',flush=True)
def physical():
    rng=np.random.default_rng(108)
    p=[I,E[1]+E[2],J,E[0]-E[3]]
    for q in [F(1,8),F(11069611,50000000)]:
        W=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
        u=rng.normal(size=16)+1j*rng.normal(size=16)
        u/=np.linalg.norm(u)
        W/=np.linalg.norm(W)
        def T(X):
            v=0
            for z in it.product(range(4),repeat=4):
                U=kron(*(p[i] for i in z))
                prob=math.prod(float(q/3 if i else 1-q) for i in z)
                v+=prob*(U@X@U.T)
            return v
        B0=T(W)
        H=T(W.conj().T@W+W@W.conj().T)-2*(B0.conj().T@B0)
        ref=np.vdot(u,H@u)
        x=kron((W@kron(J,J,J,J).T).ravel(),u).reshape(*([2]*12)).transpose(*[i+4*j for i in range(4) for j in range(3)]).reshape(8,8,8,8)
        m,d=localK(q)
        y=[]
        for a in m:
            V=np.array((a@rawB.reshape(42,-1).astype(object)).reshape(32,32)[::4,::4]/d,float)
            v=x
            for i in range(4):v=np.moveaxis(np.moveaxis(v,i,-1)@V.T,-1,i)
            y.append(np.vdot(x,v))
        assert abs(ref-(y[0]+y[1]-2*y[2]))<1e-12
    print('four-site complex input against 256 Pauli words PASS',flush=True)
def safeguards():
    # The same sign test must not certify a negative matrix.
    def rejects(f):
        try:f()
        except (AssertionError,np.linalg.LinAlgError,ValueError):return
        raise AssertionError('negative control was accepted')
    rejects(lambda:pd(np.array([[2,3],[3,1]],object)))
    x=readX()
    rejects(lambda:residual([x[0],x[1],x[2],-x[3]]))
    print('indefinite minor and wrong sign rejected PASS',flush=True)
def equivariance(projs):
    for js in types4:
        v=rows4(js);d={tuple(x):i for i,x in enumerate(v)}
        for j in range(3):
            if js[j]!=js[j+1]:continue
            u=v.copy()
            u[:,[j,j+1]]=u[:,[j+1,j]]
            ids=[d[tuple(x)] for x in u]
            for group in projs:
                f=group[js]
                assert np.max(abs(f-f[np.ix_(ids,ids)]))<1e-12
    print('equal spin permutations PASS',flush=True)
if __name__=='__main__':
    local_paulis();physical();safeguards()
