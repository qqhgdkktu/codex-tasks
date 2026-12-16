"""Rigorous separate minima and five simultaneous descent directions, with Arb.
The real stationary point is enclosed by condition5/verify.py. No NPZ is used.
"""
import numpy as np
from condition5 import verify as z
from flint import arb as b,arb_mat as mat
if not __debug__: raise RuntimeError("Enable assertions")
n=32
eye=z.eye
def tofloat(X):return np.array(X.tolist(),float)
def exact(X):
    # dyadic, accepted or rejected by ball calculations below
    r=2**36
    return mat([[b(round(r*float(t)))/r for t in s] for s in X])
def positive(Y,title):
    # real symmetric exact target. Approximate congruence, strict comparison
    P=tofloat(Y)
    L=exact(np.linalg.inv(np.linalg.cholesky((P+P.T)/2)))
    T=L*Y*L.transpose()
    m=min(T[i,i]-sum(abs(T[i,j]) for j in range(T.ncols()) if i!=j) for i in range(T.nrows()))
    print(title,m.str(6))
    assert m>0
def gram(A):return A.transpose()*A
u,W,mu=z.u,z.W,z.mu
rho=z.phi(u*u.transpose())
D=z.D(W)
positive(D+u*u.transpose()-eye(n)*b('.0072'),'lifted input bound')
shift=b('.001')
alpha=b('.00007')
positive(rho-eye(n)*((shift+alpha)/2),'Sylvester gap')
# C sends v to Phi(v u^t), A(X)=rho X + X rho - .001 X
C=[z.phi(z.vec([int(i==j) for i in range(n)])*u.transpose()) for j in range(n)]
lam,O=np.linalg.eigh(tofloat(rho))
Y=[exact(O@((O.T@tofloat(c)@O)/(lam[:,None]+lam[None,:]-.001))@O.T) for c in C]
E=[c-rho*y-y*rho+y*shift for c,y in zip(C,Y)]
def columns(X):return mat([x.entries() for x in X]).transpose()
c,y,e=map(columns,(C,Y,E))
T=eye(n)/2-c.transpose()*y-y.transpose()*e-gram(e)/alpha
Q=exact(np.linalg.eigh(tofloat(T))[1][:,2:])
positive(Q.transpose()*T*Q,'30 directions in Schur complement')
# Propose a five-dimensional subspace for the joint Hessian
def channel(X):
    out=X.copy()
    for i in range(5):
        d=1<<i
        M=out.reshape(-1,n//(2*d),2,d,n//(2*d),2,d)
        v=float(z.h)*(M[:,:,0,:,:,0,:]+M[:,:,1,:,:,1,:])
        out*=float(z.l)
        M[:,:,0,:,:,0,:]+=v
        M[:,:,1,:,:,1,:]+=v
    return out
def find():
    x=tofloat(u).ravel();w=tofloat(W);r=tofloat(rho)
    I=np.eye(n);B=tofloat(c);m=float(mu)
    H=np.kron(I,r)+np.kron(r,I)-2*B@B.T
    weights=np.array([i.bit_count()%2 for i in range(n)])
    A=np.flatnonzero(weights)
    L=np.flatnonzero((weights[:,None]==weights[None,:]).ravel())
    V=np.eye(n*n)[L].reshape(-1,n,n);P=channel(V);R=channel(w)
    K=(channel(w.T@V+V.swapaxes(1,2)@w+V@w.T+w@V.swapaxes(1,2))-2*(R.T@P+P.swapaxes(1,2)@R))@x
    S=np.block([[tofloat(D)[np.ix_(A,A)],K[:,A].T],[K[:,A],H[np.ix_(L,L)]]])
    tr=np.r_[np.zeros(len(A)),I.ravel()[L]]
    V=np.linalg.eigh(S+np.outer(tr,tr)/n)[1][:,:5]
    for v in V.T:
        a=np.zeros(n);a[A]=v[:len(A)]
        d=np.zeros(n*n);d[L]=v[len(A):]
        X=exact(d.reshape(n,n));X-=eye(n)*(X.trace()/n)
        assert X.trace().is_zero()
        yield exact(a[:,None]),X
P=list(find())
# u even, W odd. All x odd and all X even traceless, hence tangent.
def eval2(a,X):
    R=z.D(X)
    return (z.inner(a,D*a)+z.inner(u,R*u)+2*z.inner(a,(z.D(W+X)-R-D)*u)-mu*(z.sq(a)+z.sq(X)))
def norm2(a,X):return z.sq(a)+z.sq(X)
def form(fun):
    vs=[fun(*t) for t in P]
    def val(i,j):
        if i==j:return vs[i]
        return (fun(P[i][0]+P[j][0],P[i][1]+P[j][1])-vs[i]-vs[j])/2
    return mat([[val(i,j) for j in range(5)] for i in range(5)])
Q2=form(eval2);N=form(norm2)
positive(N,'independent directions')
positive(-Q2-N*b('.000046'),'coupled descent, 5 dimensions')
print('PASS: strict separate spectral gaps modulo phases and five real descent directions')
