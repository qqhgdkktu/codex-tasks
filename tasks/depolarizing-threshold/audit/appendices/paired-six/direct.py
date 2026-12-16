"""Independent directional check of the Schur Hessian in the computational basis."""
from search import phi,unit,np
d=np.load('audit.npz')
G,Z,S,u,V=(d[k] for k in ('G','Z','S','u','V'))
u=u.ravel()
def base(u):
    u=unit(u)
    l,P=np.linalg.eigh(phi(np.outer(u,u.conj())))
    C=phi(np.einsum('ki,j->kij',np.eye(64),u.conj()))
    K=((P.T.conj()@C@P)/np.sqrt(l[:,None]+l[None,:])).reshape(64,-1).T
    return .5*(np.eye(64)+np.outer(u,u.conj()))-K.T.conj()@K
def test(R):
    J=V.T@np.linalg.solve(R+V@V.T,V)
    return np.linalg.inv(J)-np.eye(2)
def predicted(w,F):
    return np.einsum('a,iajb,b->ij',w,F.reshape(2,98,2,98),w)
def run():
    assert np.max(abs(base(u)+V@V.T-S))<1e-12
    rng=np.random.default_rng(20261216)
    err=[];bad=[]
    L0=test(base(u))
    for k in range(18):
        w=unit(rng.normal(size=98))
        if k<6:w=np.eye(98)[[0,17,48,49,66,97][k]]
        if k in (6,7):w[49:]=0
        z=Z@(w[:49]+1j*w[49:])
        def q(h):
            return (test(base(u+h*z))+test(base(u-h*z))-2*L0)/(2*h*h)
        A=(4*q(.0005)-q(.001))/3
        err.append(np.max(abs(predicted(w,G)-A)))
        bad.append(np.max(abs(predicted(w,G.conj())-A)))
    print('18 normal directions, error',max(err),'mutation',max(bad))
    assert max(err)<2e-7 and max(bad)>1e-6
if __name__=='__main__':run()
