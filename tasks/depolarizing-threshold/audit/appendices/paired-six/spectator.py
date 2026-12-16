"""Numerical scan of normal curvatures when only the active triple is critical."""
from search import phi,exact,unit,a,T,np,sys,time
from scipy.linalg import null_space
from scipy.optimize import minimize
I=np.eye(8)
b=exact(a)[1]
U0=phi(np.outer(a,a.conj()))
A,R=np.linalg.eigh(U0)
L=R@((R.conj().T@phi(np.outer(b,a.conj()))@R)/(A[:,None]+A[None,:]))@R.conj().T
Z=null_space(a.conj()[None,:]).T
kron=np.kron
def channels(X,Y):
    V=phi(np.einsum('ki,j->kij',X,Y.conj()))
    return V
def transformed(X,R):
    return (R.conj().T@X@R).reshape(len(X),64)
def score(d,ret=False):
    d=unit(d)
    m=null_space(d.conj()[None,:]).T
    S,T=np.linalg.eigh(phi(np.outer(d,d.conj())))
    C=kron(transformed(channels(I,a),R),transformed(channels(I,d),T))
    w=(A[:,None,None,None]*S[None,None,:,None]+A[None,:,None,None]*S[None,None,None,:]).ravel()
    F=(C.conj()/w)@C.T
    U=kron(a,d);V=kron(b,d)
    H=.5*(np.eye(64)+np.outer(U,U.conj()))-F+np.outer(V,V.conj())
    D=channels(Z,a)
    B=-kron(transformed(L@D+D@L,R),transformed(channels(m,d),T))
    E=D.conj().transpose(0,2,1)
    Y=channels(Z,b).conj().transpose(0,2,1)-L@E-E@L
    Q=kron(transformed(Y,R),transformed(channels(m,d).conj().transpose(0,2,1),T))
    P=np.vstack((B+Q,1j*(B-Q))).T
    n=kron(Z,m).T
    n=np.hstack((n,1j*n))
    B0=n.conj().T@kron(phi(L.conj().T@L+L@L.conj().T),I)@n
    G=kron(phi(L),I)@n+(C.conj()/w)@P
    K=B0-(P.conj().T/w)@P-G.conj().T@np.linalg.solve(H,G)
    K=(K+K.conj().T).real/2
    v,y=np.linalg.eigh(K)
    if ret:return v[0],n@y[:,0],np.linalg.eigvalsh(H)[0]
    return v[0]
if __name__=='__main__':
    rng=np.random.default_rng(20261216)
    def rand():return unit(rng.normal(size=8)+1j*rng.normal(size=8))
    def go(x):return score(x.view(complex))
    ghz=unit(I[0]+I[-1]).astype(complex)
    seeds=[I[0].astype(complex),ghz,unit(a+rand()*.001)]
    for i in range(120):
        r=rand()
        if i%4==0:r=unit(a+r*(10**rng.uniform(-3.,.1)))
        if i%4==1:r=unit(ghz+r*(10**rng.uniform(-3.,.1)))
        if i%4==2:r=unit(r*r)
        seeds.append(r)
    f=np.array([score(d) for d in seeds])
    print('seeds',len(seeds),'min',f.min(),'max',f.max(),'control',f[:3],flush=True)
    records=[]
    for i in np.r_[np.argmin(f),np.argsort(f)[15:50:7],np.argsort(f)[55::17]]:
        m=minimize(go,seeds[i].view(float),method='L-BFGS-B',options=dict(maxiter=45,ftol=1.e-13,gtol=1e-8))
        g=unit(m.x.view(complex))
        s,z,h=score(g,True)
        d=exact(unit(kron(a,g)+.001*z))[0]
        print('seed',i,m.nit,m.success,'normal',s,'gap',h,'direct',d*1e6,flush=True)
        records.append((g,z,s,h,d))
    np.savez('spectator.npz',**{k:np.array(v) for k,v in zip('u z s h d'.split(),zip(*records))})
