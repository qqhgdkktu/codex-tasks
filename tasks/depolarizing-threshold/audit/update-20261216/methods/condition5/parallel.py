from condition import *
def H(r):
    d=len(r)
    T=ph(np.eye(d*d).reshape(d*d,d,d))
    X=T.reshape(d*d,d*d)
    return np.kron(r,np.eye(d))+np.kron(np.eye(d),r.T)
def bilinear(v,y):
    # <v| D(X,Y)|v> = Tr X^* HY where H linear in vv^*
    rho=ph(np.outer(v,v.conj()))
    return rho@y+y@rho-2*ph(ph(y)@np.outer(v,v.conj()))
def calc2(u,W):
    x,y=u.reshape(2,-1)
    w=np.einsum('iab,bxay->ixy',p,W.reshape(2,16,2,-1))/2
    rho=np.outer(x,x.conj())+np.outer(y,y.conj())
    A=H(ph(rho))
    T=ph(np.eye(256).reshape(256,16,16)).reshape(256,256)
    A-=2*T@np.kron(np.eye(16),rho.T)@T
    b=np.eye(16).ravel()
    A+=np.outer(b,b)/16
    Q=sum(kron(a,z) for a,z in zip(p[1:],w[1:]))
    c=avg(u,D(Q,Q))
    C=np.empty((3,3,256),complex)
    for i,op in enumerate(p[1:]):
        z=np.einsum('ij,jk,il->kl',op,u.reshape(2,-1),u.reshape(2,-1).conj())
        rho=ph(z)
        for j,t in enumerate(w[1:]):
            C[i,j]=(rho@t+t@rho-2*ph(ph(t)@z)).ravel()
    Z=C[np.arange(3),np.arange(3)]
    Y=np.linalg.solve(A,Z.T)
    G2=(Z.conj()@Y).real
    stiff=avg(u,D(W-Q,W-Q))
    lin=2*l*np.vdot(w[0].ravel(),Z.sum(axis=0)).real
    assert abs(stiff+lin+c-avg(u,D(W,W)))<1e-8
    return c-l*l*G2.sum(),c-l*l*np.sqrt(np.diag(G2)).sum()**2, c, G2, stiff
if __name__=='__main__':
    for i in [0,1,3]:
        d=np.load('joint%d.npz'%i)
        print(i,calc2(d['u'],d['W']))
